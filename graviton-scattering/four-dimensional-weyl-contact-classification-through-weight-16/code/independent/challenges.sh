set -euo pipefail
ulimit -c 0
for flag in -O -OO; do
  n=0
  for x in planes/code/*.py screens/src/*.py independent/*.py; do
    s=0
    "$PY" "$flag" "$x" > diag 2>&1 || s=$?
    test "$s" = 1
    grep -q 'requires Python assertions' diag
    n=$((n+1))
  done
  test "$n" = 26
  echo "$n optimized invocations rejected under $flag"
done
(cd planes
 "$PY" code/verify.py | cmp - RESULTS.tsv
 sed 's/38 of 38/37 of 38/' logs/formal/lean.log > modified
 mv modified logs/formal/lean.log
 if "$PY" code/verify.py > diag 2>&1; then exit 1; fi
 grep -q AssertionError diag
 echo 'Changed count rejected')
(cd screens
 "$PY" src/pack.py > good
 awk '!seen && sub(/104976/,"104977"){seen=1} {print} END{if (!seen) exit 1}' good > bad
 for options in normal NDEBUG; do
   args=(-O2); if [[ $options = NDEBUG ]]; then args+=(-DNDEBUG); fi
   "${CXX:-c++}" -std=c++17 "${args[@]}" src/mod.cpp -o check
   ./check 1000000007 68213 < good > pass
   grep '^PASS ' pass
   for x in bad trailing composite; do
     cp good input; p=1000000007
     case $x in bad) cp bad input;; trailing) echo 0 >> input;; composite) p=1000000008;; esac
     if ./check "$p" 68213 < input > result 2> reason; then exit 1; fi
     grep -q 'check failed' reason
     echo "$options $x rejected"
   done
 done)
