#!/usr/bin/env bash
# The project's pipeline on one toolchain, run by .github/workflows/matrix.yml on each toolchain of the fobos
# [scaffold] matrix, with the fortran-toolchains environment contract: FC, CC, CXX, TOOLCHAIN, TOOLCHAIN_OS and
# TOOLCHAIN_FAMILY (gnu, nvf, intel, lfortran: the mode tests-<family>). Created once by fobis scaffold, then the
# project's: edit it freely. The same script runs locally, in `docker run <image>` and in CI.
#
# The families in NONBLOCKING_FAMILIES are evaluated, not enforced, by scripts/ci/evaluate.sh: FoBiS tests-<family>
# only, judged against scripts/ci/<family>-known-failures.txt, always exit 0. None is: LFortran was until SELAH dadc9b7
# (the guard of selah_stepper.F90 nested, since .and. need not short-circuit); since then it passes all 16 tests and is
# blocking like any other family.
set -euo pipefail

NONBLOCKING_FAMILIES=""
case " $NONBLOCKING_FAMILIES " in *" $TOOLCHAIN_FAMILY "*) exec bash scripts/ci/evaluate.sh ;; esac

echo "toolchain: $TOOLCHAIN ($TOOLCHAIN_OS, $TOOLCHAIN_FAMILY), FC=$FC"
# the separation of time (SELAH) and space (GIDEON, SETH) operators: no copy in the tests (SELAH issue #2)
python3 scripts/check_separation.py --self-test
python3 scripts/check_separation.py
fobis fetch
fobis build --mode "tests-$TOOLCHAIN_FAMILY"
bash scripts/run_tests.sh
