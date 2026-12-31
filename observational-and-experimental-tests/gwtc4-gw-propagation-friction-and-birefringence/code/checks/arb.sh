set -euo pipefail
mkdir out
cd results
uname -sm
clang++ --version
shasum -a 256 ../src/propagation.cpp
flags=(-std=c++20 -Wall -Wextra -Werror -fno-omit-frame-pointer)
if [[ $(uname) == Darwin ]]; then
 flags+=(-I/opt/homebrew/include -L/opt/homebrew/lib)
 export ASAN_OPTIONS=halt_on_error=1:detect_leaks=0
else
 flags+=(-no-pie -fno-pie)
 export ASAN_OPTIONS=halt_on_error=1:detect_leaks=1:quarantine_size_mb=32
fi
export UBSAN_OPTIONS=halt_on_error=1
function reject(){
 local wanted="$1" code=0
 shift
 ./check "$@" > /dev/null 2>err || code=$?
 if [[ "$code" != 2 || $(cat err) != "REJECT $wanted" ]]; then cat err; exit 1; fi
 echo "$build $bits $* $(cat err)"
}
for build in Release San; do
 opts=(-O3 -DNDEBUG)
 if [[ $build == San ]]; then opts=(-g -O1 -fsanitize=address,undefined -fno-sanitize-recover=all); fi
 echo "$build ${opts[*]}"
 clang++ "${flags[@]}" "${opts[@]}" ../src/propagation.cpp -lflint -lmpfr -lgmp -o check
 if [[ $(uname) == Darwin ]]; then otool -L ./check; else ldd ./check; fi
 for bits in 256 512; do
  ./check "$bits" > "../out/$build-$bits.csv"
  for m in half forecast power units mass chiral run; do reject "$m" "$bits" "$m"; done
  reject precision 384
  cp draws.txt save
  sed '1s/ [^ ]*$/ -1/' save > draws.txt
  reject domain "$bits"
  mv save draws.txt
  cp ssb.csv save
  sed '2s/,[^,]*,/,9,/' save >ssb.csv
  reject 'SSB interval' "$bits"
  mv save ssb.csv
 done
done
for b in 256 512; do cmp "../out/Release-$b.csv" "../out/San-$b.csv"; done
echo 'exact build matches'
