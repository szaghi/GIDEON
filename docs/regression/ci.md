# Continuous integration

Every push to any branch, and every pull request, runs the suite on GitHub Actions. The workflows are thin callers of
the reusable workflows of [fortran-toolchains](https://github.com/szaghi/fortran-toolchains), which build and test in
container images with the compilers installed; they are managed by `fobis scaffold` from the `[scaffold]` section of
`fobos`. A newer push to the same ref cancels the running checks.

| Workflow | When | What runs | Where |
|---|---|---|---|
| [`ci.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/ci.yml) | push, pull request | `fobis fetch`, then `fobis rule --ex makecoverage-analysis`: the tests with coverage, the coverage badge, the R16P tests, the generator check, the examples, the docs check | `linux-gnu` image |
| [`matrix.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/matrix.yml) | push, pull request | [`scripts/ci/matrix.sh`](https://github.com/szaghi/GIDEON/blob/main/scripts/ci/matrix.sh): `fobis fetch`, `fobis build --mode tests-$TOOLCHAIN_FAMILY`, `bash scripts/run_tests.sh` | `linux-gnu`, `linux-nvhpc`, `linux-oneapi`, `linux-lfortran` images |
| [`fpm.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/fpm.yml) | push, pull request | `fpm test` and `fpm build --profile release` (the tests listed in `fpm.toml`) | `linux-gnu` image |
| [`docs.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/docs.yml) | a successful CI run on the default branch, or by hand | the formal API and the VitePress site, with CI's coverage badge, deployed to GitHub Pages | `linux-gnu` image |
| [`release.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/release.yml), [`install.yml`](https://github.com/szaghi/GIDEON/blob/main/.github/workflows/install.yml) | a `vX.Y.Z` tag | the GitHub release, then the release installed on a fresh runner as its users do (`scripts/install.sh`, fpm) | runner |

## The coverage run and the quadruple precision

`ci.yml` runs one FoBiS rule, the same that runs locally:

```ini
[rule-makecoverage-analysis]
rule_1 = fobis rule --ex makecoverage           # clean, build tests-gnu-coverage, run the suite
rule_2 = bash scripts/compute-coverage.sh       # gcov over the .gcda files: docs/public/coverage.json
rule_3 = fobis build --mode tests-gnu-r16       # then the tests in quadruple precision
rule_4 = bash scripts/run_tests.sh --exe-dir exe-r16
rule_5 = python3 scripts/gen_gideon.py --check  # the rows (C1) and the generated sources up to date
rule_6 = bash scripts/run_examples.sh           # the tutorials' and the cookbook's programs, R8P and R4P outputs
rule_7 = python3 scripts/check_docs.py          # the pages against the code
```

The coverage is the line coverage of `src/lib/` summed by `gcov` (`scripts/compute-coverage.sh`, after `makecoverage` strips third-party and test-driver `.gcda`/`.gcno` files); the
badge of the site reads the `coverage.json` of the last run on the default branch. The quadruple-precision build is in
the same rule because it is where the orders of every kernel are observed ([A1](/verification/orders)): a change
that breaks the order of a wide stencil passes every R8P test and fails here. The last three rules hold the
documentation to the code: a row or a generated source edited by hand, an example whose output changed, a page that
names a procedure the library does not have, or a public entity no page names, fails CI
([From the data to the pages](/verification/#from-the-data-to-the-pages)).

## The matrix and its floating-point flags

The matrix builds `tests-gnu`, `tests-nvf`, `tests-intel` or `tests-lfortran` (the family of the image) and runs the whole suite,
including the bitwise contracts: the mirrors and symmetries ([C3](/verification/properties)), the dispatch
([C4](/verification/dispatch)) and the bitwise equality with ADAM ([C5](/verification/adam)). Two compilers
need a flag for them to hold, and the test modes set it (`fobos`, `[common-variables]`):

```ini
# ifx's default fp-model (fast=1) reassociates inlined arithmetic: the pair form's exact symmetries and the bitwise
# equality with ADAM (7 curl values 1 ulp off) need the operations as written
$FP_INT  = -fp-model=precise
# nvfortran's -fast vectorises for the CPU that compiles (-tp=host): the CI runners are a mix of CPUs, and on some the
# longer sums are reordered and the bitwise equality with ADAM breaks at s = 4, 5 (-Kieee alone fixed one runner, not
# all: 2026-11-17, 27 values off on a runner the developer's AVX2 CPU never reproduced). The test modes therefore use
# strict IEEE and a fixed target, haswell (AVX2 + FMA, every x86-64 CI runner has it), so that every machine compiles
# the same code; the libraries and the benchmarks keep -fast alone, tuned for their host.
$FP_NVF = -Kieee -tp=haswell
```

- **ifx, `-fp-model=precise`**, in every Intel mode, libraries included: GIDEON's results are defined by the order
  of the operations in the generated code. With the default model, ifx reassociates the pair form after inlining, and
  the bitwise contracts break.
- **nvfortran, `-Kieee -tp=haswell`**, in the test modes only: the libraries and the benchmarks keep `-fast`, whose
  vectorisation depends on the CPU that compiles. The CI runners are a mix of CPUs: on some the equality with ADAM
  broke at the widest stencils, first with `-fast` alone, then, on another runner, with `-Kieee` too (the record in
  `fobos`, above). The tests use strict IEEE and a fixed target, so that every machine compiles, and the tests assert,
  the same code.
- **gfortran** needs no flag: `-O3` (the release profile) keeps the operations as written.

Every family is blocking. A family that GIDEON cannot enforce yet goes into `NONBLOCKING_FAMILIES` of `matrix.sh`,
which hands it to [`scripts/ci/evaluate.sh`](https://github.com/szaghi/GIDEON/blob/main/scripts/ci/evaluate.sh): the
same build and suite, judged against `scripts/ci/<family>-known-failures.txt` (an unlisted failure is a regression, a
listed test that passes is fixed), reported in the job summary, always exit 0. LFortran was evaluated so until SELAH
nested the guard of `selah_stepper.F90` (`.and.` need not short-circuit); the list is empty since.

## What CI does not run

- the GPU: no runner has one. The device tests run locally (`tests-nvf-oac` and `tests-nvf-omp`, [C6](/verification/device));
- the R4P builds (`tests-*-r4`): locally, with their golden file ([Golden values](./golden));
- the mutation run, which rebuilds the suite once per mutant ([Mutation testing](./mutation));
- `scripts/run_report.sh`, which regenerates the data, tables, figures and casts of these pages: run it after a
  change of the generator or the kernels, and commit what it writes.
