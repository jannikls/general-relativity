set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
uname -sm
python3 -B -c 'import sys,flint;print(sys.version,flint.__version__,flint.__FLINT_VERSION__)'
if command -v sha256sum >/dev/null; then sha256sum cones.py iwp.py; else shasum -a 256 cones.py iwp.py; fi
python3 -B cones.py
python3 -B iwp.py
