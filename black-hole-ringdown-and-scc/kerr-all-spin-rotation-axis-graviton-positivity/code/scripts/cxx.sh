set -euo pipefail
opts=()
if [[ $(uname) = Darwin ]]; then opts=(-I/opt/homebrew/include -L/opt/homebrew/lib); fi
for mode in release sanitize; do
 if [[ $mode = release ]]; then flags=(-O3 -DNDEBUG); else
  flags=(-O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
  if [[ $(uname) = Linux ]]; then flags+=(-no-pie); fi
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
 fi
 echo "${flags[@]}"
 c++ -std=c++17 "${flags[@]}" scripts/arbcheck.cpp ${opts[@]:+"${opts[@]}"} -lflint -lmpfr -lgmp -o reconstruct
 for b in 256 512; do ./reconstruct "$b" "logs/C/angular/$b" |tee results/$mode-$b.log; done
done
