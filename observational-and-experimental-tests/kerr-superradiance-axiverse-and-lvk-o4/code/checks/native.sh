#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
d=$(mktemp -d "$PWD/.native.XXXXXXXX")
trap 'rm -rf -- "$d"' EXIT
export TMPDIR="$d" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if [[ $(uname -s) = Darwin ]]; then
 cxx=clang++; libs=(-I/opt/homebrew/include -L/opt/homebrew/lib -lflint -lgmp -lmpfr)
 runtime=$(clang++ -print-resource-dir)/lib/darwin/libclang_rt.asan_osx_dynamic.dylib
 pre=DYLD_INSERT_LIBRARIES
else
 cxx=g++; libs=(-lflint -lgmp -lmpfr)
 runtime="$(g++ -print-file-name=libasan.so):$(g++ -print-file-name=libubsan.so)"
 pre=LD_PRELOAD
fi
$cxx --version
python3 checks/feed.py >"$d"/inputs
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1:quarantine_size_mb=16:malloc_context_size=8 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
for variant in release sanitized; do
 if [[ $variant = release ]];then flags=(-O3 -DNDEBUG);else flags=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all);fi
 echo "$variant ${flags[*]}"
 "$cxx" -std=c++17 -pthread "${flags[@]}" checks/native.cpp code/scout.cpp "${libs[@]}" -o "$d/$variant"
 "$d/$variant" <"$d"/inputs
done
# Exercise every target proof under the sanitizer runtimes. Prebuilt wheels remain uninstrumented.
echo "preload $pre=$runtime"
mkdir "$d/live"
runpython(){ env "$pre=$runtime" python3 -B "$@"; }
(
 cd data
 runpython -c 'import ctypes,flint;print("ASan runtime",ctypes.CDLL(None).__asan_init,"flint",flint.__version__)'
 runpython ../code/cert.py all.csv 4 >"$d/live/all.jsonl"
 echo "finished point evaluations"
 for combo in first:strip third:extra_strip fourth:dd_strip tiles:tiles; do
  runpython ../code/strip.py "${combo%:*}.csv" >"$d/live/${combo#*:}.jsonl"
  echo "finished $combo"
 done
)
python3 checks/feed.py "$d/live" >"$d"/live_inputs
"$d"/sanitized < "$d"/live_inputs
echo 'PASS runtime replay and native audits'
