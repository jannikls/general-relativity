set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$PWD" PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1
flags="-DNDEBUG"
py=$(command -v python3)
case "$1" in
arm) flags="-DNDEBUG -I/opt/homebrew/include -L/opt/homebrew/lib";;
linuxA|linuxB) ulimit -v 1100000;;
*) exit 2;;
esac
 date -u; uname -sm; echo "workers <=2"; c++ --version
"$py" -c 'import numpy,flint;print(numpy.__version__,flint.__version__,flint.__FLINT_VERSION__)'
