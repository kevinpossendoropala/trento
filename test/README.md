# Tests

## Running them

```bash
cmake -S . -B build -DNATIVE=OFF
cmake --build build --target trento test-trento
ctest --test-dir build -LE quarantine        # the tests
ctest --test-dir build -L quarantine         # the known issues: expected to fail
python3 -m pytest                            # the helpers of the physics checks
```

The test program is not part of the default build (`make` builds `trento` only, as
before). Building it downloads the Catch2 v2.13.10 single header, checked against its
SHA256. Every Catch test case is one CTest test (named with `_` for spaces); to run one
directly: `build/test/test-trento "sparse output"`.

TRENTo seeds its random engine from the hardware. The test program seeds it with a fixed
number instead, so two runs of one build see the same events; set `TRENTO_TEST_SEED` to
try another. Outputs are never compared with stored files: another compiler or library
version may legitimately give other events.

TRENTo caches the partonic cross section in `$XDG_DATA_HOME/trento` (default
`~/.local/share/trento`). CTest points `XDG_DATA_HOME` at `build/test/data`, so the tests
never touch the home directory.

## What they check

Inherited from upstream TRENTo (Duke), repaired for this fork:
- `test_nucleus.cxx`: the nuclear species, Woods-Saxon sampling, deformed nuclei, minimum
  distance (the deformed-nucleus constructor gained `omega` and `beta3`);
- `test_nucleon.cxx`: nucleon profiles, participation, the fitted cross section;
- `test_event.cxx`: thickness grids and the reduced thickness against slower direct sums;
- `test_collider.cxx`, `test_output.cxx`: events, impact parameters, seeds, binary
  collisions, standard output, text and HDF5 files;
- `test_fast_exp.cxx`.

The repairs: `util.cxx` gives the options this fork added their command-line defaults;
the collider tests read only the event lines of the standard output (the fork prints more);
the text-file test sets `output-format`, which the fork requires; and the grid comparison
of that test now requires every element to match (upstream combined them with `||`). The
upstream assertions the fork breaks are kept as known issues, below.

Added for this fork, `test_fork.cxx` (exact, or at the round-off of the printed numbers):
- `-S` sparse files: `TA<n>.dat`, `TB<n>.dat`, `ic<n>.dat`, a header line
  `event step multiplicity xmin ymin`, then `y x value` for every positive cell, at the
  cell's lower corner (the convention ICCING reads);
- `--output DIR --output-format`: one block-grid text file per event;
- `--ncoll` lists: one line per binary collision (p+p: one, at the origin);
- the `Deformed` species: number of nucleons and radius from `-A -R -a -W --beta2/3/4`;
  the built-in deformed species keep upstream's parameters;
- `-K Gamma` and `-K LogNormal`: the same numbers as `std::gamma_distribution(k, 1/k)` and
  `std::lognormal_distribution(0, k)`;
- `-F Linear`: `T_R = norm (T_A T_B)^(3/4)` in every cell;
- centrality selection: events kept only between the dictionary's entropies.

`test_cli.cxx` runs the program itself: help, seeds, text and sparse files, `--ncoll`,
configuration files, fixed impact parameter, an unknown projectile, centrality selection.

## Known issues

Catch tag `[known_issue]`, CTest label `quarantine`. Each describes something that looks
wrong and was reported; it fails today. In CI they run in a step that never blocks, and
the summary flags one that starts to pass. Once the behaviour is decided, a test moves to
the main suite or is deleted.

| test | what it shows |
|---|---|
| text files are written with output alone | upstream `--output DIR` writes the events; here nothing is written without `--output-format`, and the run ends normally |
| a non-empty output directory is refused | upstream's check is commented out: events can be mixed with or overwrite earlier ones |
| quiet prints nothing | `-q` still prints the impact-parameter range, " run events " and every multiplicity |
| o is the short form of output | `-o` is given to both `--output` and `--entropy-dict-dir`: "option '-o' is ambiguous" |
| an unknown fluctuation type throws an exception | `throw new std::runtime_error` throws a pointer; `-K Nope` aborts |
| an unknown reduced-thickness form is refused | `-F Nope` is accepted and stops at the first event with "bad_function_call" |
| the cross-section cache tells nucleon-width-probability apart | the cross section is computed with `-N` but cached under `-w`: runs with and without `-N` share one entry |
| centrality without a dictionary is refused | no `--entropy-dict-dir`: segmentation fault |
| a centrality not in the dictionary is refused | the dictionary is read until both values match exactly; otherwise forever |
| Deformed without a nucleon number is refused | `-A` defaults to 0, and a nucleus without nucleons never collides: endless loop |
| collision lists stay out of the working directory | `--ncoll` without `--output` writes `ncoll_list<n>.dat` into the current directory |
| output-format without output names the missing option | today: "boost::bad_any_cast" |

Reported without a test (see the pull request): `-F GluonSpectrum` reads past the
thickness grids (AddressSanitizer: heap-buffer-overflow at `event.cxx:219`) and has
integer divisions (`sqrt(5/2)`, `1/5`, `1/2`); the three-parameter Fermi acceptance
`(1 + w r^2/R^2)/(1 + exp((r - R)/a))` exceeds 1 for larger `w` and then biases the
sampled radii; `-K LogNormal` has mean `exp(k^2/2)`, not 1 (its own comment says so);
with an HDF5 file name `--output-format` writes the HDF5 file only.

## Physics checks

`test/physics/`: longer runs compared with closed forms and integrals, measured, not
judged; see its README.

## Continuous integration

`.github/workflows/`:
- `ci.yml`, on every pull request and push: GCC 13 and Clang 18 with HDF5, the tests, the
  helpers' tests, the known issues (not blocking), the unit tests again under
  AddressSanitizer and UndefinedBehaviorSanitizer, a summary, and lint (pre-commit hooks
  for the test and CI files, actionlint). The job "CI result" is green only when all of
  them are.
- `physics.yml`: the physics checks, nightly, by hand, and on pull requests that change
  `src/` or the checks.
- `coverage.yml`: everything above with `--coverage`, the physics checks with few events,
  sent to Codecov; informational, never blocking.
