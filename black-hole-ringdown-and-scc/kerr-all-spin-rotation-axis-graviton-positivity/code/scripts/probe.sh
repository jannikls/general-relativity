set -euo pipefail
export LC_ALL=C
ulimit -c 0
 c++ --version
flags=(-std=c++17 -pthread -DNDEBUG)
if [[ ${1:-san} = release ]]; then
 echo "Limit (KiB) $(ulimit -v) per process, sequential children"
 flags+=(-O3)
else
 flags+=(-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
 export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
 if [[ $(uname) = Darwin ]]; then export PATH=/opt/homebrew/bin:$PATH; flags+=(-I/opt/homebrew/include -L/opt/homebrew/lib); else flags+=(-no-pie); fi
fi
echo "${flags[*]}"
cd src
for unit in rates ratesb tail tails gain cross reference/gain; do
 echo "compile $unit"
 c++ "${flags[@]}" -I. "$unit.cpp" -lflint -lmpfr -lgmp -o "$unit"
done
root=$PWD
negative(){
 if "$@" >neg.log 2>&1; then echo accepted; exit 1; fi
 grep '^FAILED ' neg.log
}
negative ./gain 128 1 </dev/null
negative ./cross 128
if true; then
 for name in gain cross tail rates ratesb tails; do negative "./$name"; done
 negative ./gain 512 0 </dev/null
 echo 1 >truncated; negative ./gain 256 1 <truncated
fi
for b in 256 512; do
 echo "Testing $b"; date -u
 dir=../logs/C/angular/$b
 for u in rates ratesb; do
  for k in 0 1375 3065; do
   ./"$u" "$b" 1 "$k" 3094 2>progress |tail -1 |tee ../results/"$b-$u-$k.txt"
   test "$(wc -w <../results/"$b-$u-$k.txt")" -eq 6
  done
 done
 ./tails "$b"
 ./tail "$b" 2 11
 (cd "$dir"; "$root/cross" "$b"|tee "$root/../results/$b-cross.txt" |tail -1
  cp ledger.txt old; sed '1s/105420908/105420909/' old > ledger.txt
  negative "$root/cross" "$b"
  mv old ledger.txt)
 awk 'NR==FNR{keep[FNR]=($1==0||$1==19||$1==29);next}keep[FNR]' "$dir/index.txt" "$dir/jobs.txt" > trio
 ./gain "$b" 2 <trio > ../results/"$b-trio.txt"
 test "$(wc -l <../results/"$b-trio.txt")" -eq 205
 head -1 trio | ./reference/gain "$b" 1
 echo "PASS $b"
done
echo FINISHED; date -u
