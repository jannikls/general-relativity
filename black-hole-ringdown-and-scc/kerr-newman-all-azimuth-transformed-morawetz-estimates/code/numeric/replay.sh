#!/bin/bash
set -euo pipefail
out=$1
shift
opts=()
if [[ $(uname) == Darwin ]];then opts=(-I/opt/homebrew/include -L/opt/homebrew/lib);fi
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1:malloc_context_size=2:quarantine_size_mb=32 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
for mode in "$@"; do
 mkdir -p "$out/$mode"
 case $mode in
 default) flags=(-O3);;
 release) flags=(-O3 -DNDEBUG);;
 sanitize) flags=(-O2 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer);;
 *) exit 2;;
 esac
 for name in certify tails old_trial cover; do
   echo "$mode $name"
   cxx=g++; if [[ $mode == sanitize ]];then cxx=clang++;fi
   "$cxx" -std=c++17 -pthread "${flags[@]}" "${opts[@]}" "$name.cpp" -lflint -lmpfr -lgmp -o probe
   (
    uname -sm; echo "$cxx -std=c++17 -pthread ${flags[*]}"
    shasum -a 256 "$name.cpp"
    if [[ $name == tails ]]; then shasum -a 256 certify.cpp; fi
    if [[ $name == old_trial ]]; then shasum -a 256 cover.cpp; fi
    for bits in 128 256 512;do
     set --
     case "$name" in certify) set -- "$out/$mode/$bits.forest";; cover) set -- 2 "$out/$mode/$bits.tree";; esac
     if [[ $bits == 128 ]];then
      if ./probe "$bits" "$@";then exit 9;else test $? = 2;fi
      echo "invalid precision rejected"
      continue
     fi
     ./probe "$bits" "$@"
     case "$name" in certify) cmp "$out/$mode/$bits.forest" "$out/reference.forest";; cover) cmp "$out/$mode/$bits.tree" "$out/reference.tree";; esac
    done
    echo PASS
   ) > "$out/$mode/$name.log"
 done
done
