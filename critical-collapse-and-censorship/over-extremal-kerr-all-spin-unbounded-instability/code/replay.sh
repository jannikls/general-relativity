#!/bin/bash
# Run from the sealed source directory. Nothing is built here.
set -euo pipefail
mode=${1:-check}
case "$mode" in check|full|lean|shifted|boundary) ;; *) echo "Choose check, shifted, boundary, full or lean" >&2; exit 2 ;; esac
# Require exactly the flat release inventory, including hidden files in the count.
export LC_ALL=C
shopt -s dotglob nullglob
files=(TECHNICAL_NOTES.md Bounds.lean OverExtremalKerr.lean NUMERICAL_METHOD.md README.md
  {anchors,birth,check,exact,exclude,identities,labels,modes,throat,wind}.py
  {anchors,edge,exact,identities,labels,mode,post}{256,512}.json
  {tail,wind}{10,11,12,20,21,22}_{256,512}.json cross.json windows.json
  kernel.log lean.sh mutants.idx mutations.awk mutations.log negative.log replay.sh tube.cpp)
actual=(*)
[[ ${#files[@]} == 63 && ${#actual[@]} == 64 ]] || exit 2
for f in SHA256SUMS "${files[@]}"; do
  [[ -f $f && ! -L $f ]] || exit 2
done
# Never pass unvalidated paths to shasum. Reject malformed, missing or repeated rows.
awk 'length($1)!=64 || $1 !~ /^[0-9a-f]+$/ || $0!=$1"  "$2 {exit 1}
     {print $2}' SHA256SUMS | cmp - <(printf '%s\n' "${files[@]}" | sort)
shasum -a 256 -c SHA256SUMS
work=$(mktemp -d "${TMPDIR:-/tmp}/kerr.XXXXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
if [[ $mode == lean ]]; then
  cp *.lean mutations.awk lean.sh "$work/"
  (cd "$work" && bash lean.sh)
  for f in kernel.log mutants.idx; do cmp "$f" "$work/$f"; done
  exit
fi
if [[ $mode == check ]]; then
  python3 check.py
  exit
fi
if [[ $mode == shifted ]]; then
  python3 check.py shifted 256
  python3 check.py shifted 512
  exit
fi
cp *.py tube.cpp windows.json Bounds.lean "$work/"
cp cross.json "$work/reference.json"
mkdir "$work/saved"
cp *256.json *512.json "$work/saved/"
(
  cd "$work"
  g++ -S -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fPIC tube.cpp -o tube.s
  as tube.s -o tube.o
  ld -shared tube.o -o tube.so -L"$(dirname "$(g++ -print-file-name=libstdc++.so)")" -lstdc++ -lm -lgcc_s -lc
  if [[ $mode == boundary ]]; then
    python3 wind.py 384 10 11 12 20 21 22
    python3 - <<'END'
import json
rows=[json.load(open('wind'+i+'_384.json'))['results'][0] for i in ('10','11','12','20','21','22')]
assert [v['index'] for v in rows]==[0,1,1,2,2,4]
assert sum(v['arcs'] for v in rows)==177405
print('384-bit boundary confirmed')
END
    exit
  fi
  for b in 256 512; do
    python3 exact.py "$b"
    python3 identities.py "$b"
    python3 modes.py "$b" 1 1.000001 1.00499 1.1 e0.1 e0.0014142 k1.4 k1 k1.000001
    python3 throat.py "$b" .001,-.84 .001,-1.49 .001,-2.09 .000216,-.84 .0000467,-.84 .0000101,-.84 .00000218,-.84 .000000471,-.84
    python3 birth.py "$b" 2223 0223 1223 0112 1112 1113 1213 2213 2224 0214 2214 2324 1315
    python3 labels.py "$b"
    python3 wind.py "$b" 10 11 12 20 21 22
    python3 anchors.py "$b"
    python3 exclude.py "$b" 10 11 12 20 21 22
  done
  python3 check.py
)
