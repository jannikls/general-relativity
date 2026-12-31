set -eu
py=${py:-python3}
# Preserve the actual binary64 knots and log densities in a simple wire format.
"$py" -B - <<'PY'
from zipfile import ZipFile
from io import BytesIO
import numpy as np
with ZipFile('data/raw/ceffyl_data.zip') as zipdata, open('hd.bin','wb') as out:
    for label,shape in [('freqs',(30,)),('log10rhogrid',(10000,)),('density',(30,10000))]:
        path,=[n for n in zipdata.namelist() if '{hd}' in n and n.endswith('/'+label+'.npy')]
        a=np.load(BytesIO(zipdata.read(path)),allow_pickle=False).squeeze()
        if a.shape!=shape or a.dtype!=np.dtype('<f8') or not np.isfinite(a).all(): raise ValueError(path)
        out.write(a.tobytes(order='C'))
PY
shasum -a 256 hd.bin src/interval.cpp data/raw/*
if [ "$(uname -s)" = Darwin ]; then
  compiler=clang++
  flags=(-I/opt/homebrew/include -L/opt/homebrew/lib -I/opt/homebrew/opt/gmp/include -I/opt/homebrew/opt/mpfr/include)
  export ASAN_OPTIONS=halt_on_error=1:detect_leaks=0
  export CLANG_MODULE_CACHE_PATH="${TMPDIR:-.}/modules"
else
  compiler=g++
  flags=(-no-pie)
  export ASAN_OPTIONS=halt_on_error=1:detect_leaks=1
fi
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
"$compiler" --version
for type in release sanitized; do
  opts=(-O3 -DNDEBUG)
  if [ "$type" = sanitized ]; then opts=(-g -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer); fi
  set -x
  "$compiler" -std=c++17 -Wall -Wextra -pthread "${flags[@]}" "${opts[@]}" src/interval.cpp -lflint -lmpfr -lgmp -o "$type"
  ./"$type" > "$type.out"
  set +x
  shasum -a 256 "$type.out"
  if [ "$type" = release ]; then cat "$type.out"; else cmp release.out sanitized.out; echo 'sanitizer output byte identical'; fi
done
# Ensure release checks survive NDEBUG. Negate the first frequency, expect a domain rejection.
"$py" -B -c "import struct; f=open('hd.bin','r+b'); f.write(struct.pack('<d',-1.0)); f.close()"
if ./release > bad.log 2>&1; then exit 1; fi
grep -F 'REJECT frequency' bad.log
