"""Tests of the helpers of test/physics/run_check.py: they decide what the physics
checks compare, so they are checked against cases with a known answer."""

import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "physics"))
import run_check as rc  # noqa: E402


def test_event_lines_skip_the_other_lines():
    out = (
        "0 13.3496\n run events \n81.2899\n"
        "0   5.1  300  1.2e+02  0.1  0.2  0.3  0.4\n"
        "1   6.1  200  9.0e+01  0.1  0.2  0.3  0.4\n"
    )
    rows = rc.event_lines(out)
    assert rows.shape == (2, 8)
    assert list(rows[:, 0]) == [0, 1]


def test_event_lines_with_ncoll():
    out = "0 1.0 2 1 3.0e+00 0.1 0.2 0.3 0.4\n0 1.0 2 3.0e+00 0.1 0.2 0.3 0.4\n"
    assert rc.event_lines(out, ncoll=True).shape == (1, 9)
    assert rc.event_lines(out).shape == (1, 8)


def test_generalized_mean():
    assert rc.pmean(1, 2.0, 4.0) == 3.0
    assert rc.pmean(0, 2.0, 8.0) == 4.0
    assert math.isclose(rc.pmean(-1, 2.0, 6.0), 3.0)
    assert rc.pmean(-1, 0.0, 6.0) == 0.0


def test_collision_probability_is_cut_at_six_widths():
    w = 0.5
    assert rc.collision_probability(2.999, 10.0, w) > 0
    assert rc.collision_probability(3.001, 10.0, w) == 0
    assert math.isclose(
        float(rc.collision_probability(0.0, 10.0, w)), 1 - math.exp(-10.0 / (4 * math.pi * w * w))
    )


def test_convolution_of_gaussians():
    h = 0.1
    x = np.arange(-10, 10 + h / 2, h)
    X, Y = np.meshgrid(x, x, indexing="ij")

    def gauss(s, x0=0.0):
        return np.exp(-((X - x0) ** 2 + Y**2) / (2 * s * s)) / (2 * math.pi * s * s)

    out = rc.convolve(gauss(1.0, 1.0), gauss(0.7), h)
    assert np.abs(out - gauss(math.hypot(1.0, 0.7), 1.0)).max() < 1e-12


def test_thickness_is_normalized():
    x, T = rc.thickness_grid(16, 2.6, 0.5, 0.2, 10.0)
    assert math.isclose(T.sum() * 0.2 * 0.2, 1.0)
    assert T.shape == (len(x), len(x))


def test_glauber_of_two_protons_is_the_collision_probability():
    # A nucleus of one nucleon at the origin is not a Woods-Saxon species; check the
    # integral with a very narrow one instead: Npart -> 2 P(b), Ncoll -> P(b).
    rc.WOODS_SAXON["narrow"] = (1, 0.01, 0.01)
    try:
        npart, ncoll = rc.glauber_expectation("narrow", 1.0, 13.5, 0.5, h=0.05, half=4.0)
    finally:
        del rc.WOODS_SAXON["narrow"]
    p = float(rc.collision_probability(1.0, 13.5, 0.5))
    assert math.isclose(ncoll, p, rel_tol=2e-3)
    assert math.isclose(npart, 2 * p, rel_tol=2e-3)


def test_sparse_files_are_read_in_grid_units(tmp_path):
    f = tmp_path / "TA0.dat"
    f.write_text("0 0.5 12.3 -2 -2\n-2 -1.5 0.25\n-1 -2 1.5\n")
    step, cells = rc.read_sparse(f)
    assert step == 0.5
    assert cells == {(0, 1): 0.25, (2, 0): 1.5}
