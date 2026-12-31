set -eu
export BITS=512 LAYER_GB=2.4 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p bin inputs
export TMPDIR="$PWD/bin"
python3 -B - <<'PY'
import layers,tarfile,io
with tarfile.open(fileobj=io.BytesIO(layers.sources())) as t:t.extractall('bin',filter='data')
PY
cd bin
python3 -B shells.py 2 12 shells2.json >/dev/null
