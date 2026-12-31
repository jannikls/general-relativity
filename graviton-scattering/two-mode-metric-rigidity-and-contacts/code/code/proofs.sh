set -euo pipefail
L=${LEAN:-lean}
"$L" --version | grep "version 4.37.1"
python3 code/mutate.py generate
for f in lean/*.lean; do
  echo "FILE $f"; sha256sum "$f"
  case "$f" in
    *Bad*) rc=0; "$L" -j2 "$f" > bad.log 2>&1 || rc=$?
      cat bad.log
      python3 code/mutate.py verify
      test "$rc" = 1
      echo "mutation rejection rc=$rc";;
    *) "$L" -j2 "$f";;
  esac
done
sed -e "s/a + b + c ≤ 4/a + b + c ≤ 5/" -e "/^#print/d" lean/Finite.lean > Order.lean
sed -e "s/3\*f (t+2)/4*f (t+2)/" -e "/^#print/d" lean/Valuation.lean > Difference.lean
sed -e "6s/(1)\*x0/(0)*x0/" -e "/^#print/d" lean/Contact.lean > Minor.lean
for f in Order Difference Minor; do
  sha256sum "$f.lean"
  ret=0; "$L" -j2 "$f.lean" > transcript 2>&1 || ret=$?
  cat transcript
  test "$ret" = 1
  grep -E "error: (omega|linarith|unsolved goals|ring)" transcript >/dev/null
  if grep -Ei "timeout|unknown (identifier|module)|sorryAx|warning:" transcript; then exit 1; fi
  echo "REJECTED $f"
done
