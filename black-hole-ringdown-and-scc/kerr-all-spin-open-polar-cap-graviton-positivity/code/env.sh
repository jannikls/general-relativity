export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
if [[ $(uname) = Darwin ]]; then
 export CLANG_MODULE_CACHE_PATH=$PWD/clang PATH=/opt/homebrew/bin:$PATH PYTHONPATH=$PWD/packages
 extra="-I/opt/homebrew/include -L/opt/homebrew/lib"
else
 export PATH=$PATH
 extra=""
fi
