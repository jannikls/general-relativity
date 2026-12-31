set -eu
. ./lean_env.sh
test "$(grep -c 'depends on axioms:' ax.log)" = 53
grep '^theorem ' Certificate.lean Entropy.lean | cut -d' ' -f2 | sort > names
test "$(sort -u names | wc -l)" = 53
sed -n "s/^'Hair\.\([^']*\)' depends on axioms:.*/\1/p" ax.log | sort | diff - names
test "$(wc -l < remaining)" = 53
awk 'NR==FNR {orig[FNR]=$0;next} $1=="theorem"{nm=$2;start=FNR} orig[FNR]!=$0 {print FNR,start,nm}' Certificate.lean Mutant.lean > changes
test "$(wc -l < changes)" = 21
while read -r n start name; do
  awk -v n="$n" 'NR==FNR{if(FNR==n)m=$0;next} {print (FNR==n ? m : $0)}' Mutant.lean Certificate.lean > Solo.lean
  stop=$(awk -v start="$start" 'NR>start && ($1=="theorem" || $1=="end"){print NR;exit}' Certificate.lean)
  if lean -j2 Solo.lean > one 2>&1; then echo "SURVIVED $name";exit 1;fi
  awk -F: -v lo="$start" -v hi="$stop" '/^Solo.lean:[0-9]+:[0-9]+: error/ && $2+0>=lo && $2+0<hi{ok=1;print}END{exit !ok}' one || { cat one; exit 1; }
  echo "SINGLE REJECTION $name line $n"
done < changes
sed 's@G (S/(π\^2\*u\^2))) = π/2@G (S/(π^2*u^2))) = π/4@' Entropy.lean > Half.lean
diff -u Entropy.lean Half.lean || :
if lean -j2 Half.lean > one 2>&1; then exit 1;fi
grep '^Half.lean:.*error' one
echo 'EXTRA REJECTION entropy_integral'
