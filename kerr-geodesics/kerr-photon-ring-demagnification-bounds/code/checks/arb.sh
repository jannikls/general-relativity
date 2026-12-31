#!/bin/bash
# Run in a disposable copy of src with this script. Changes seeds and kerr.hpp.
set -euo pipefail
exec 2>&1
uname -sm
flags=()
if [[ $(uname -s) == Darwin ]]; then
  for lib in flint gmp mpfr; do
    prefix=$(brew --prefix "$lib")
    flags+=(-I"$prefix/include" -L"$prefix/lib")
  done
  export CLANG_MODULE_CACHE_PATH="$PWD/clang-cache"
fi
hash_ring(){
  if command -v sha256sum >/dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi
}
hash_ring *.hpp run.cpp seeds.tsv arb.sh
c++ --version | head -1
build_ring(){
    c++ -std=c++17 -Wall -O2 -pthread "${flags[@]}" run.cpp -o run -lflint -lmpfr -lgmp
}
build_ring
for bits in 256 512; do
  ./run "$bits" >"$bits.tsv"
  hash_ring "$bits.tsv"
  echo "BEGIN $bits"
  cat "$bits.tsv"
  echo "END $bits"
done
cp seeds.tsv orig
reject_ring(){
  if ./run 256 > mut.out 2>&1; then echo "SURVIVED $1"; exit 1; fi
  grep -m1 "^REJECT $2" mut.out
  echo "MUTATION FAILED AS EXPECTED $1"
}
sed '1s/^0.05/0.04/' orig >seeds.tsv
reject_ring inner 'IE D bracket'
sed '2s/^5.04/5.05/' orig >seeds.tsv
reject_ring annulus 'finite root'
sed '50s/^2.77/2.78/' orig >seeds.tsv
reject_ring twin 'twin contraction'
cp orig seeds.tsv
cp kerr.hpp original.hpp
sed 's/return 2\*ell/return 4*ell/' original.hpp >kerr.hpp
build_ring
reject_ring factor 'edge'
echo "ARITHMETIC VERIFIED"
