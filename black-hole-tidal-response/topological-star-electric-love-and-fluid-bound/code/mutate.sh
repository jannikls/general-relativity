#!/usr/bin/env bash
# Use a clean directory in the matching Lean environment.
set -euo pipefail
lean --version | grep 'version 4.37.1,'
lean -j4 -o Certificate.olean Certificate.lean > baseline.log 2>&1 || { cat baseline.log; exit 1; }
test ! -s baseline.log
echo "baseline accepted with no diagnostics"
test ! -e mutants
mkdir mutants
reject () {
  local name=$1 old=$2 new=$3
  local file=mutants/$name.lean report=mutants/$name.txt
  awk -v t="$name" -v from="$old" -v to="$new" '
    /^theorem / {active=($2==t)}
    active && !hit && index($0,from) {p=index($0,from); $0=substr($0,1,p-1) to substr($0,p+length(from)); hit=1}
    {print}
    END {if(!hit) exit 3}' Certificate.lean > "$file"
  if lean -j2 "$file" > "$report" 2>&1; then echo "SURVIVED $name"; exit 4; fi
  local start end
  start=$(awk -v t="$name" '$1=="theorem"&&$2==t {print NR}' "$file")
  end=$(awk -v n="$start" 'NR>n && ($1=="theorem" || $1=="end" || $1=="def") {print NR;exit}' "$file")
  awk -F: -v lo="$start" -v hi="$end" '/: error:/ && $2+0>=lo && $2+0<hi {ok=1} END{if(!ok) exit 1}' "$report" || { cat "$report"; exit 5; }
  if grep -Ei 'unexpected token|unknown identifier|timeout|maximum heartbeats|unknown module|type mismatch|invalid field|out of memory' "$report"; then exit 6; fi
  echo "REJECT $name [$old -> $new] $(grep -m1 ': error:' "$report")"
}
reject coeff_eq '2*((n:ℝ)+1)' '3*((n:ℝ)+1)'
reject shifted_operator '2*n' '3*n'
reject indicial_factor '4*a' '3*a'
reject leg_two 'leg x 6' 'leg x 7'
reject leg_three 'leg x 12' 'leg x 10'
reject leg_four 'leg x 20' 'leg x 21'
reject leg_five 'leg x 30' 'leg x 32'
reject speed 'X^2-1' 'X^2+1'
reject source_det '= -4' '= -3'
reject flux_gravity '-4*u' '-3*u'
reject constraint_K '-4*x' '-5*x'
reject ty_reduction '+2*u' '+3*u'
reject resonance_factor 'n-2*l-1' 'n-2*l-2'
reject beta2_det '3*b^6' '4*b^6'
reject beta2_square '12*b' '13*b'
reject beta3_det '18375' '18374'
reject super_squares '13*' '12*'
reject barrier_balance '6*x' '5*x'
reject k_lower '37120' '37119'
reject mag_static '3-8' '3-7'
reject cluster_integral '18-24' '18-25'
echo 'PASS 21 independent statement mutations'

