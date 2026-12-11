# Physics checks

```bash
cmake --build build --target trento
python3 test/physics/run_check.py --exe build/src/trento --work /tmp/trento_checks --all --report report.md
python3 test/physics/run_check.py --exe build/src/trento --work /tmp/trento_checks glauber
python3 test/physics/run_check.py --exe build/src/trento --work /tmp/trento_checks --all --capped  # few events
```

Needs Python 3 with NumPy, SciPy and PyYAML. Each check runs trento with the options of
`checks.yaml` and writes a Markdown table and a `result.json`. The partonic cross section
is cached in `<work>/xdg`, not in the home directory.

A check fails only if a run fails, an output is missing, or a quantity is outside a
tolerance of `tolerances.yaml`. That file is empty: the numbers below are measurements,
and the tolerances are for the maintainers to set.

## The checks

**pp_impact**: minimum-bias p+p (100000 events, w = 0.5 fm, sigma_NN = 6.4 fm^2). The
impact parameters follow 2 pi b P(b), P(b) = 1 - exp(-sigma_p exp(-b^2/4w^2)/(4 pi w^2)),
with sigma_p read from trento's cache; chi^2 of a 30-bin histogram. Also the integral of
2 pi b P(b) up to 6w, which the fit of sigma_p makes equal to sigma_NN.

**glauber**: Pb+Pb at b = 0, 6, 10 fm (400 events each), mean Npart and Ncoll against
their expectation for nucleons placed independently by the Woods-Saxon density:
Ncoll = A B integral of T_A p_B and Npart = A integral of T_A [1 - (1 - p_B)^B] + (A<->B),
p_B(s) being the probability to meet one given nucleon of B (T_B convolved with P).
TRENTo samples a 1000-point piecewise-linear version of the density; the integral uses
the density itself.

**reduced_thickness**: Pb+Pb with `-S`, p = 1, 0, -1, normalization 1.7, fluctuations off
(k = 1e12). Every cell of `ic<n>.dat` against norm M_p of `TA<n>.dat` and `TB<n>.dat`; and
the sum of TA + TB times the cell area against Npart.

**pp_eccentricity**: p+p at b = 0.4, 1.0, 1.6 fm without fluctuations. For p = 1 the
reduced thickness is two Gaussians at +-b/2, e2 = d^2/(d^2 + 2w^2), d = b/2; for p = 0 it
is their geometric mean, one centred Gaussian, e2 = 0; e3 = 0 for both.

**fluctuations**: the mean nucleon weight of `-K Gamma` and `-K LogNormal`: p+p at b = 0
with p = 1 has multiplicity proportional to the mean of the two weights, so its mean over
20000 events divided by the multiplicity without fluctuations is the mean weight.

## Measured on Delta (GCC 13.3, Boost 1.78, 2026-12-11; 23 s in all)

pp_impact: sigma_p = 13.4986 fm^2; integral / sigma_NN - 1 = 3.0e-8; chi^2 = 28.2 / 29,
p = 0.50, largest pull 1.97.

glauber:

| b [fm] | quantity | mean | error | integral | mean/integral - 1 | pull |
|---|---|---|---|---|---|---|
| 0 | Npart | 408.78 | 0.15 | 408.89 | -0.00028 | -0.77 |
| 0 | Ncoll | 1897.7 | 4.2 | 1890.8 | +0.0037 | +1.66 |
| 6 | Npart | 264.45 | 0.74 | 265.02 | -0.0022 | -0.77 |
| 6 | Ncoll | 919.4 | 5.0 | 921.0 | -0.0018 | -0.32 |
| 10 | Npart | 103.33 | 0.74 | 103.64 | -0.0031 | -0.43 |
| 10 | Ncoll | 219.8 | 2.4 | 221.9 | -0.0096 | -0.88 |

reduced_thickness: largest relative difference of ic from norm M_p 8.5e-6 (p = 1), 6.9e-6
(p = 0), 6.2e-6 (p = -1), the six printed digits; no cell missing or extra; sum of TA + TB
over Npart 0.999989 to 0.999990.

pp_eccentricity:

| b [fm] | p | e2 | e2 exact | e3 |
|---|---|---|---|---|
| 0.4 | 1 | 0.0740773 | 0.0740741 | 2.0e-8 |
| 0.4 | 0 | 5.5e-5 | 0 | 0 |
| 1.0 | 1 | 0.333344 | 0.333333 | 2.0e-7 |
| 1.0 | 0 | 7.1e-4 | 0 | 0 |
| 1.6 | 1 | 0.561415 | 0.561404 | 6.2e-7 |
| 1.6 | 0 | 5.2e-3 | 0 | 0 |

The p = 0 values come from the code's cut of each nucleon's thickness at 5 widths: the
geometric mean of two cut Gaussians is not round. A direct computation on the same grid
gives 5.54e-5, 7.13e-4 and 5.16e-3 with the cut and 1e-17 without it.

fluctuations:

| type | k | mean weight | error | exp(k^2/2) |
|---|---|---|---|---|
| Gamma | 1.0 | 1.0045 | 0.0051 | |
| Gamma | 0.5 | 0.9978 | 0.0070 | |
| LogNormal | 0.5 | 1.1370 | 0.0031 | 1.1331 |
| LogNormal | 1.0 | 1.6644 | 0.0113 | 1.6487 |

Gamma weights have mean 1; LogNormal weights have mean exp(k^2/2), not 1, as the
comment in `src/random.cxx` says.
