#!/usr/bin/env bash
# Run in a disposable copy with Elan, Git, Bash and Python 3 available.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2 LEAN_NUM_THREADS=2
unset LEAN_PATH LEAN_SRC_PATH
cd "$(dirname "$0")/lean"
if test -f export.py; then python3 -B export.py --check; fi
if test ! -d .lake/packages/mathlib/.lake/build/lib/lean/Mathlib; then
  lake exe cache get >&2
fi
before=$(python3 -B verify.py --digests)
printf '%s\n' "$before"
date -u
lake --version
lean --version
python3 -B verify.py --dependencies
echo 'lake build'
lake build
echo 'lake env leanchecker -v Rotscc'
lake env leanchecker -v Rotscc
echo 'PASS project modules'
date -u
echo 'lake env leanchecker --fresh -v Rotscc'
lake env leanchecker --fresh -v Rotscc
echo 'PASS fresh kernel replay'
test "$before" = "$(python3 -B verify.py --digests)"
echo 'PASS source stability'
date -u
python3 -B verify.py --axioms
