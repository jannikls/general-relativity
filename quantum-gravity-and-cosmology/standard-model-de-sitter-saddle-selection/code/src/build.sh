# Serial build inside the disposable working directory created by the runner.
set -euo pipefail
clang++ --version
flags=(-std=c++17 -Wall -Wextra -Werror)
if [[ $(uname) == Darwin ]]; then
  flags+=(-I/opt/homebrew/include -L/opt/homebrew/lib)
  timer=(/usr/bin/time -l)
  export ASAN_OPTIONS=halt_on_error=1:detect_leaks=0
else
  timer=(/usr/bin/time -f 'peak KiB %M exit %x')
  export ASAN_OPTIONS=halt_on_error=1:detect_leaks=1
  cg=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)
  if [[ -n "${REQUIRE_CAP:-}" ]]; then
    [[ $(cat "$cg/memory.max") == "$REQUIRE_CAP" && $(cat "$cg/memory.swap.max") == 0 ]] || exit 88
    echo "memory.swap.max 0"
  fi
  if [[ -r "$cg/memory.max" ]]; then echo "memory.max $(cat "$cg/memory.max")"; fi
fi
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
for mode in Release Sanitized; do
  opt=(-O3 -DNDEBUG)
  if [[ "$mode" == Sanitized ]]; then
    opt=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
  fi
  echo "compile $mode ${flags[*]} ${opt[*]} ASAN_OPTIONS=$ASAN_OPTIONS"
  "${timer[@]}" clang++ "${flags[@]}" "${opt[@]}" cert.cpp -lflint -lmpfr -lgmp -o cert
  for prec in 256 512; do
    echo "start $mode $prec"
    "${timer[@]}" ./cert "$prec"
    echo "pass $mode $prec"
  done
done
if [[ -r "${cg:-/dev/null}/memory.peak" ]]; then echo "memory.peak $(cat "$cg/memory.peak")"; fi
