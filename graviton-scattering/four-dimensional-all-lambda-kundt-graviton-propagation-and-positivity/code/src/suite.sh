#!/usr/bin/env bash
# Run in a new scratch directory on an approved compute host. python-flint 0.9.0.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD"
case "$(uname -s)" in
  Linux) ulimit -v 1100000 ;;
  Darwin) ;;
  *) exit 2 ;;
esac
hostname
date -u
python -B - <<'PY'
import sys,flint,hashlib,glob
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
flint.ctx.threads=1
print(sys.version,"python-flint",flint.__version__,"threads",flint.ctx.threads)
for path in sorted(glob.glob('*.py')+['suite.sh']):
    print(hashlib.sha256(open(path,'rb').read()).hexdigest(),path)
PY
for options in "" "static" "polar" "polar static"; do
  python -B obstruction.py $options
done
python -B check.py plain
python -B check.py plain polar
python -B shock.py
python -B strings.py 1024
# Negative control must fail specifically at the Einstein residual.
if python -B check.py wrong > curvature.log 2>&1; then exit 3; fi
grep -F 'AssertionError: background Einstein residual' curvature.log
echo "PASS wrong curvature rejected"
echo "PASS suite"
