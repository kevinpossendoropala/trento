#!/usr/bin/env python3
"""Run the physics checks of TRENTo (test/physics/README.md).

    run_check.py --exe build/src/trento --work /tmp/trento-physics --all
    run_check.py --exe build/src/trento --work /tmp/trento-physics pp_impact glauber
    run_check.py --exe build/src/trento --work /tmp/trento-physics --all --capped   (coverage)

Every check runs trento in <work>/<check> and compares what it prints or writes with a
closed form or a numerical integral. The partonic cross section is cached in
<work>/xdg (XDG_DATA_HOME), never in the home directory. The numbers go to
<work>/<check>/result.json, a Markdown report to --report (default: standard output).

A check fails only if trento fails, an output is missing or malformed, or a quantity is
outside a tolerance of test/physics/tolerances.yaml. That file is empty: every
comparison is measured and shown, not judged.

--capped runs few events and judges nothing; the coverage build uses it.
"""

import argparse
import json
import math
import os
import pathlib
import subprocess
import sys
import time

import numpy as np
import yaml

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent.parent

# src/nucleon.cxx
MAX_IMPACT_WIDTHS = 6.0
# src/nucleus.cxx: (A, R, a) of the spherical Woods-Saxon species
WOODS_SAXON = {"Cu": (62, 4.20, 0.596), "Au": (197, 6.38, 0.535), "Pb": (208, 6.62, 0.546)}


class CheckFailed(Exception):
    pass


def run_trento(exe, folder, args, xdg):
    """Run trento with `args` (a list) in `folder`; return its standard output."""
    folder.mkdir(parents=True, exist_ok=True)
    xdg.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, XDG_DATA_HOME=str(xdg))
    r = subprocess.run(
        [str(exe)] + [str(a) for a in args], cwd=folder, env=env, capture_output=True, text=True
    )
    (folder / "stdout.txt").write_text(r.stdout)
    (folder / "stderr.txt").write_text(r.stderr)
    if r.returncode != 0:
        raise CheckFailed(f"trento {' '.join(map(str, args))} exited with {r.returncode}")
    return r.stdout


def event_lines(stdout, ncoll=False):
    """The event lines: event b npart [ncoll] mult e2 e3 e4 e5. This fork also prints
    other lines (the impact-parameter range, ' run events ', each multiplicity)."""
    width = 9 if ncoll else 8
    rows = []
    for line in stdout.splitlines():
        words = line.split()
        if len(words) == width and words[0].isdigit():
            rows.append([float(w) for w in words])
    return np.array(rows)


def partonic_cross_section(xdg, width, sigma_nn):
    """The partonic cross section trento cached for one constituent of this width."""
    path = xdg / "trento" / "cross_section.cache"
    for line in path.read_text().splitlines():
        m, w, wc, s, sp = line.split()
        if (
            int(m) == 1
            and abs(float(w) - width) < 1e-6
            and abs(float(wc) - width) < 1e-6
            and abs(float(s) - sigma_nn) < 1e-6
        ):
            return float(sp)
    raise CheckFailed(f"no cached cross section for width {width}, sigma_nn {sigma_nn}")


def collision_probability(d, sigma_p, w):
    """P(collision) of two nucleons (one constituent each) at transverse distance d:
    1 - exp(-sigma_p T_nn(d)), T_nn(d) = exp(-d^2/4w^2) / (4 pi w^2), zero beyond 6w
    (NucleonCommon::participate)."""
    d = np.asarray(d, dtype=float)
    p = -np.expm1(-sigma_p / (4 * math.pi * w * w) * np.exp(-d * d / (4 * w * w)))
    return np.where(d * d > (MAX_IMPACT_WIDTHS * w) ** 2, 0.0, p)


def table(rows, header):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for row in rows:
        cells = [f"{c:.6g}" if isinstance(c, float) else str(c) for c in row]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Checks


def check_pp_impact(exe, work, spec, capped):
    """b of minimum-bias p+p against P(b) db ~ 2 pi b P(b) db, and the fit of sigma_p."""
    from scipy.stats import chi2 as chi2_dist

    w, sigma_nn = spec["nucleon_width"], spec["cross_section"]
    events = 2000 if capped else spec["events"]
    bmax = MAX_IMPACT_WIDTHS * w
    out = run_trento(
        exe,
        work,
        ["p", "p", events, "--random-seed", spec["seed"], "-w", w, "-x", sigma_nn]
        + ["--b-max", bmax, "--grid-max", 1, "--grid-step", 0.5],
        work.parent / "xdg",
    )
    rows = event_lines(out)
    if len(rows) != events:
        raise CheckFailed(f"{len(rows)} event lines, expected {events}")
    b = rows[:, 1]
    sigma_p = partonic_cross_section(work.parent / "xdg", w, sigma_nn)

    grid = np.linspace(0.0, bmax, 200001)
    density = 2 * math.pi * grid * collision_probability(grid, sigma_p, w)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy 1.26 has only trapz
    integral = trapezoid(density, grid)  # = sigma_nn by construction of sigma_p

    nbins = spec["bins"]
    edges = np.linspace(0.0, bmax, nbins + 1)
    counts, _ = np.histogram(b, edges)
    cdf = np.concatenate([[0.0], np.cumsum((density[1:] + density[:-1]) / 2 * np.diff(grid))])
    expected = len(b) * np.diff(np.interp(edges, grid, cdf)) / cdf[-1]
    used = expected > 5
    pulls = (counts[used] - expected[used]) / np.sqrt(expected[used])
    chi2 = float(np.sum(pulls**2))
    ndf = int(np.sum(used)) - 1
    result = {
        "events": int(len(b)),
        "sigma_partonic": sigma_p,
        "integral_2pi_b_P": float(integral),
        "integral_over_sigma_nn_minus_1": float(integral / sigma_nn - 1),
        "chi2": chi2,
        "ndf": ndf,
        "p_value": float(chi2_dist.sf(chi2, ndf)),
        "largest_pull": float(np.max(np.abs(pulls))),
        "b_beyond_bmax": int(np.sum(b > bmax)),
    }
    text = table(
        [
            ["events", result["events"]],
            ["sigma_partonic (cache) [fm^2]", sigma_p],
            ["integral of 2 pi b P(b) db / sigma_NN - 1", result["integral_over_sigma_nn_minus_1"]],
            ["chi2 / ndf of the b histogram", f"{chi2:.1f} / {ndf}"],
            ["p-value", result["p_value"]],
            ["largest pull", result["largest_pull"]],
        ],
        ["quantity", "value"],
    )
    return result, text


def thickness_grid(A, R, a, h, half):
    """Normalized Woods-Saxon thickness T(x, y) (integral 1) on a square grid."""
    x = np.arange(-half, half + h / 2, h)
    z = np.linspace(-R - 12 * a, R + 12 * a, 801)
    X, Y = np.meshgrid(x, x, indexing="ij")
    s2 = X**2 + Y**2
    T = np.zeros_like(s2)
    for zz in z:
        T += 1.0 / (1.0 + np.exp((np.sqrt(s2 + zz * zz) - R) / a))
    T *= z[1] - z[0]
    T /= T.sum() * h * h
    return x, T


def convolve(f, g, h):
    """(f * g)(x_m) = sum_i f(x_i) g(x_m - x_i) h^2 on the grid, both centred, by FFT
    (zero-padded, so the convolution is linear, not periodic)."""
    n = f.shape[0]
    c = n // 2
    F = np.fft.rfft2(f, s=(2 * n, 2 * n))
    G = np.fft.rfft2(g, s=(2 * n, 2 * n))
    full = np.fft.irfft2(F * G, s=(2 * n, 2 * n))
    return full[c : c + n, c : c + n] * h * h


def shift_x(T, cells):
    """T moved by an integer number of cells along x (first index)."""
    out = np.zeros_like(T)
    if cells >= 0:
        out[cells:, :] = T[: T.shape[0] - cells, :]
    else:
        out[:cells, :] = T[-cells:, :]
    return out


def glauber_expectation(species, b, sigma_p, w, h=0.1, half=20.0, _cache={}):
    """Mean Npart and Ncoll of independent Woods-Saxon nucleons at impact parameter b,
    nucleus A at +b/2 and B at -b/2 (Collider::sample_collision for equal nuclei)."""
    A, R, a = WOODS_SAXON[species]
    if (species, h, half) not in _cache:
        _cache[(species, h, half)] = thickness_grid(A, R, a, h, half)
    x, T = _cache[(species, h, half)]
    cells = int(round(b / 2 / h))
    if abs(cells * h - b / 2) > 1e-9:
        raise CheckFailed(f"b/2 = {b / 2} is not a multiple of the integration step {h}")
    TA, TB = shift_x(T, cells), shift_x(T, -cells)
    X, Y = np.meshgrid(x, x, indexing="ij")
    P = collision_probability(np.sqrt(X**2 + Y**2), sigma_p, w)
    pA = convolve(TB, P, h)  # probability that a nucleon of A at s meets one given nucleon of B
    pB = convolve(TA, P, h)
    npart = (
        A * np.sum(TA * (1 - (1 - pA) ** A)) * h * h + A * np.sum(TB * (1 - (1 - pB) ** A)) * h * h
    )
    ncoll = A * A * np.sum(TA * pA) * h * h
    return float(npart), float(ncoll)


def check_glauber(exe, work, spec, capped):
    """Mean Npart and Ncoll at fixed b against the integral over independent nucleons."""
    w, sigma_nn, species = spec["nucleon_width"], spec["cross_section"], spec["species"]
    events = 20 if capped else spec["events"]
    xdg = work.parent / "xdg"
    rows, result = [], {}
    for b in spec["impact_parameters"]:
        out = run_trento(
            exe,
            work / f"b{b}",
            [species, species, events, "--random-seed", spec["seed"], "--ncoll"]
            + ["-w", w, "-x", sigma_nn, "--b-min", b, "--b-max", b]
            + ["--grid-max", 3, "--grid-step", 1],
            xdg,
        )
        ev = event_lines(out, ncoll=True)
        if len(ev) != events:
            raise CheckFailed(f"b = {b}: {len(ev)} event lines, expected {events}")
        sigma_p = partonic_cross_section(xdg, w, sigma_nn)
        npart_int, ncoll_int = glauber_expectation(species, b, sigma_p, w)
        entry = {}
        for name, col, integral in (("npart", 2, npart_int), ("ncoll", 3, ncoll_int)):
            mean = float(ev[:, col].mean())
            err = float(ev[:, col].std(ddof=1) / math.sqrt(len(ev)))
            entry[name] = {
                "mean": mean,
                "error": err,
                "integral": integral,
                "relative": mean / integral - 1,
                "pull": (mean - integral) / err if err > 0 else None,
            }
            rows.append([b, name, mean, err, integral, mean / integral - 1, entry[name]["pull"]])
        result[f"b{b}"] = entry
    text = (
        f"{species}+{species}, {events} events per b, sigma_NN = {sigma_nn} fm^2, w = {w} fm; "
        "the integral uses the Woods-Saxon density itself (trento samples a 1000-point "
        "piecewise-linear version of it).\n\n"
        + table(
            rows,
            ["b [fm]", "quantity", "mean", "error", "integral", "mean/integral - 1", "pull"],
        )
    )
    return result, text


def read_sparse(path):
    """A sparse file: header, then 'y x value'. Returns {(y, x): value} in grid units."""
    lines = path.read_text().splitlines()
    head = lines[0].split()
    step, ymin = float(head[1]), float(head[4])
    cells = {}
    for line in lines[1:]:
        y, x, v = map(float, line.split())
        cells[(round((y - ymin) / step), round((x - ymin) / step))] = v
    return step, cells


def pmean(p, a, b):
    if abs(p) < 1e-12:
        return math.sqrt(a * b)
    if p < 0 and (a < 1e-12 or b < 1e-12):
        return 0.0
    return (0.5 * (a**p + b**p)) ** (1 / p)


def check_reduced_thickness(exe, work, spec, capped):
    """ic = norm M_p(TA, TB) cell by cell (sparse files), and sum of TA + TB = npart."""
    events = 1 if capped else spec["events"]
    norm = spec["normalization"]
    rows, result = [], {}
    for p in spec["p"]:
        out = run_trento(
            exe,
            work / f"p{p}",
            ["Pb", "Pb", events, "--random-seed", spec["seed"], "-p", p, "-n", norm]
            + ["-k", spec["fluctuation"], "--output", "events", "--output-format", "-S"],
            work.parent / "xdg",
        )
        ev = event_lines(out)
        worst, missing, extra, ratio = 0.0, 0, 0, []
        for n in range(events):
            folder = work / f"p{p}" / "events"
            step, TA = read_sparse(folder / f"TA{n}.dat")
            _, TB = read_sparse(folder / f"TB{n}.dat")
            _, IC = read_sparse(folder / f"ic{n}.dat")
            for cell in set(TA) | set(TB):
                expected = norm * pmean(p, TA.get(cell, 0.0), TB.get(cell, 0.0))
                if expected <= 0:
                    continue
                if cell not in IC:
                    missing += 1
                    continue
                worst = max(worst, abs(IC[cell] / expected - 1))
            extra += len(set(IC) - (set(TA) | set(TB)))
            ratio.append((sum(TA.values()) + sum(TB.values())) * step * step / ev[n, 2])
        result[f"p{p}"] = {
            "largest_relative_difference": worst,
            "ic_cells_missing": missing,
            "ic_cells_without_TA_TB": extra,
            "thickness_over_npart": {"min": min(ratio), "max": max(ratio)},
        }
        rows.append([p, worst, missing, extra, min(ratio), max(ratio)])
    text = (
        f"Pb+Pb, {events} events per p, normalization {norm}, fluctuation k = "
        f"{spec['fluctuation']} (nucleon weights 1 to about 1e-6). The files print six "
        "significant digits.\n\n"
        + table(
            rows,
            [
                "p",
                "largest abs(ic / (norm M_p) - 1)",
                "ic cells missing",
                "ic cells without TA, TB",
                "min sum(TA+TB) dxy^2 / npart",
                "max",
            ],
        )
    )
    return result, text


def check_pp_eccentricity(exe, work, spec, capped):
    """p+p at fixed b without fluctuations: e2 = d^2/(d^2 + 2w^2) for p = 1 (two
    Gaussians at +-d = b/2), e2 = 0 for p = 0 (their geometric mean is one centred
    Gaussian); e3 = 0 for both by symmetry."""
    w = spec["nucleon_width"]
    rows, result = [], {}
    for b in spec["impact_parameters"]:
        for p in (1, 0):
            out = run_trento(
                exe,
                work / f"b{b}_p{p}",
                ["p", "p", 1 if capped else spec["events"], "--random-seed", spec["seed"]]
                + ["-p", p, "-k", spec["fluctuation"], "-w", w, "--b-min", b, "--b-max", b]
                + ["--grid-max", spec["grid_max"], "--grid-step", spec["grid_step"]],
                work.parent / "xdg",
            )
            ev = event_lines(out)
            d = b / 2
            e2_exact = d * d / (d * d + 2 * w * w) if p == 1 else 0.0
            e2, e3 = float(ev[:, 4].max()), float(ev[:, 5].max())
            result[f"b{b}_p{p}"] = {"e2": e2, "e2_exact": e2_exact, "e3": e3}
            rows.append([b, p, e2, e2_exact, e2 - e2_exact, e3])
    text = (
        f"w = {w} fm, grid step {spec['grid_step']} fm, fluctuation k = {spec['fluctuation']}; "
        "e2 and e3 as printed (largest over the events).\n\n"
        + table(rows, ["b [fm]", "p", "e2", "e2 exact", "difference", "e3 (exact 0)"])
    )
    return result, text


def check_fluctuations(exe, work, spec, capped):
    """Mean nucleon weight: p+p at b = 0 with p = 1 has multiplicity proportional to
    (w_A + w_B)/2; its mean over events, divided by that without fluctuations, is the
    mean weight. Gamma has mean 1; LogNormal(0, k) has mean exp(k^2/2)."""
    events = 200 if capped else spec["events"]
    common = ["--b-min", 0, "--b-max", 0, "-p", 1, "--grid-max", 3, "--grid-step", 0.1]
    xdg = work.parent / "xdg"
    reference = event_lines(
        run_trento(exe, work / "none", ["p", "p", 1, "-k", 1e12] + common, xdg)
    )[0, 3]
    rows, result = [], {}
    for kind, k in spec["cases"]:
        ev = event_lines(
            run_trento(
                exe,
                work / f"{kind}_{k}",
                ["p", "p", events, "--random-seed", spec["seed"], "-K", kind, "-k", k] + common,
                xdg,
            )
        )
        weights = ev[:, 3] / reference
        mean = float(weights.mean())
        err = float(weights.std(ddof=1) / math.sqrt(len(weights)))
        unit = 1.0
        lognormal = math.exp(k * k / 2)
        result[f"{kind}_{k}"] = {"mean": mean, "error": err, "exp_k2_over_2": lognormal}
        rows.append([kind, k, mean, err, (mean - unit) / err, lognormal])
    text = f"p+p at b = 0, {events} events.\n\n" + table(
        rows, ["type", "k", "mean weight", "error", "pull from 1", "exp(k^2/2)"]
    )
    return result, text


KINDS = {
    "pp_impact": check_pp_impact,
    "glauber": check_glauber,
    "reduced_thickness": check_reduced_thickness,
    "pp_eccentricity": check_pp_eccentricity,
    "fluctuations": check_fluctuations,
}


def judge(name, result, tolerances):
    """Apply test/physics/tolerances.yaml: <check>: {<a.b.quantity>: <largest allowed value>}."""
    failures = []
    for quantity, limit in (tolerances or {}).get(name, {}).items():
        value = result
        for part in quantity.split("."):
            value = value.get(part) if isinstance(value, dict) else None
        if value is None:
            failures.append(f"{quantity}: not measured")
        elif abs(value) > limit:
            failures.append(f"{quantity} = {value:.3g}, more than {limit} in size")
    return failures


def to_json(obj):
    if isinstance(obj, dict):
        return {k: to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("checks", nargs="*")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--exe", required=True, help="the trento executable")
    parser.add_argument("--work", required=True, help="directory for the runs")
    parser.add_argument("--capped", action="store_true", help="few events, nothing judged")
    parser.add_argument("--report", help="write the Markdown report here (appended)")
    args = parser.parse_args(argv)

    settings = yaml.safe_load((HERE / "checks.yaml").read_text())
    tolerances = yaml.safe_load((HERE / "tolerances.yaml").read_text()) or {}
    names = list(settings["checks"]) if args.all else args.checks
    unknown = [n for n in names if n not in settings["checks"]]
    if unknown or not names:
        parser.error(f"unknown or no checks: {unknown}; known: {list(settings['checks'])}")
    exe = pathlib.Path(args.exe).resolve()
    work = pathlib.Path(args.work).resolve()
    commit = subprocess.run(
        ["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True
    ).stdout.strip()

    report = [f"## TRENTo physics checks{' (capped)' if args.capped else ''}", ""]
    failed = []
    for name in names:
        spec = settings["checks"][name]
        t0 = time.time()
        try:
            result, text = KINDS[spec["kind"]](exe, work / name, spec, args.capped)
            problems = [] if args.capped else judge(name, result, tolerances)
            status = "failed: " + "; ".join(problems) if problems else "measured"
        except CheckFailed as e:
            result, text, status = {}, None, f"failed: {e}"
        if status.startswith("failed"):
            failed.append(name)
        (work / name).mkdir(parents=True, exist_ok=True)
        record = {
            "check": name,
            "status": status,
            "seconds": time.time() - t0,
            "commit": commit,
            "capped": args.capped,
            "result": result,
        }
        (work / name / "result.json").write_text(json.dumps(to_json(record), indent=1))
        report += [f"### {name}: {status}", "", " ".join(spec.get("about", "").split()), ""]
        if text:
            report += [text, ""]
        print(f"{name}: {status} ({time.time() - t0:.0f} s)", file=sys.stderr)

    text = "\n".join(report) + "\n"
    if args.report:
        with open(args.report, "a") as f:
            f.write(text)
    else:
        print(text)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
