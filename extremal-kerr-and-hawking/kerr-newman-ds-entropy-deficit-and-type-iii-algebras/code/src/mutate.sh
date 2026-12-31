#!/bin/bash
# Build matched pairs. Each declaration is independent and imports the verified originals.
set -euo pipefail
cat > Cases.txt <<'EOF'
Geometry|mass_relation|2*m =|3*m =
Geometry|charge_relation|Q^2 = x*y|Q^2 = 2*x*y
Geometry|square_core|-4*Q^2|-3*Q^2
Geometry|j_relation|= a*(x+y)|= 2*a*(x+y)
Geometry|certificate|z x y a/(2*X a)|z x y a/(3*X a)
Geometry|ext_root|v) = 0|v) = 1
Geometry|ext_ge_charge|u^2 ≤|u^2 ≥
Geometry|factor|b+(E|b-(E
Geometry|comparison|v ≤ b|v ≥ b
Geometry|temp_numerator|(y-x)^2*|(y-x)^3*
Geometry|temp_iff|= -T L|= T L
Geometry|ext_scale|= L*ext|= L^2*ext
Geometry|area_relation|= (2*π|= (3*π
Geometry|physical_bound_and_iff|≤ loss|≥ loss
Consequences|warm_product|X a + a^2|X a - a^2
Consequences|warm_charge|^2+a^2/X|^2-a^2/X
Consequences|warm_mass|^2-(j|^2+(j
Consequences|warm_spin|^2-(q|^2+(q
Consequences|warm_derivative|= 2*(y-x)|= 3*(y-x)
Consequences|warm_gap_product|=2*a^2|=3*a^2
Consequences|warm_period|= π*|= 2*π*
Consequences|j_cap|3-2*√2|3-3*√2
Radiation|mode_identity|= n*(log|= 2*n*(log
Radiation|mode_iff|≤ 1|≤ 2
Radiation|saturation|= 1 :=|= 2 :=
Radiation|greybody_bound|g ≤ 1|g ≤ 2
Radiation|strict_gain|x ≤ 0|0 ≤ x
Radiation|no_radiation|= 0 :=|= 1 :=
Radiation|balance_of_two|(b-c)*w|(b+c)*w
Radiation|frame_change|-t*(b-c)|+t*(b-c)
Radiation|gap_identity|1+a^2|1-a^2
Radiation|half_lattice|-b/2|-b/3
Radiation|signed_bose|= -1-1/|= -1+1/
Radiation|rotor_square|c^2/(4*b)|c^2/(3*b)
Radiation|paired_trace|2 ≤|3 ≤
EOF
for mode in Control Mutant; do
  cat > "$mode.lean" <<'EOF'
import Geometry
import Consequences
import Radiation
open Real
set_option maxHeartbeats 1500000
set_option maxErrors 200
EOF
  : > "$mode.map"
  k=0
  while IFS='|' read -r file th old new; do
    k=$((k+1))
    start=$(wc -l < "$mode.lean")
    awk -v mode="$mode" -v k="$k" -v th="$th" -v old="$old" -v new="$new" '
      /^namespace /{ns=$2}
      /^variable /{vars=$0}
      /^theorem / && $2==th {
         print "namespace " ns
         print vars
         on=1
         sub("theorem " th, "theorem " mode k "_" th)
      }
      on && !NF {exit}
      on {
        if (!found && (j=index($0,old))) {
          found=1
          if(mode=="Mutant") $0=substr($0,1,j-1) new substr($0,j+length(old))
        }
        print
      }
      END {if(!found) exit 2; print "end " ns}
    ' "$file.lean" >> "$mode.lean"
    echo "$k $th $((start+1)) $(wc -l < "$mode.lean")" >> "$mode.map"
  done < Cases.txt
done
bash lean.sh Control.lean > control.log 2>&1 || { cat control.log; exit 1; }
echo "control statements compiled: $k"
diff -U0 Control.lean Mutant.lean > diff.log || test $? = 1
if bash lean.sh Mutant.lean > rejection.log 2>&1; then exit 1; else rc=$?; fi
test "$rc" = 1
if grep -iE 'unknown identifier|unknown module|unexpected token|timeout|timed out|heartbeats|maximum recursion|stack overflow|object file|no such file|unknown option' rejection.log; then exit 1; fi
awk -F'[: ]+' 'NR==FNR{th[$1]=$2; for(i=$3;i<=$4;i++) id[i]=$1; n=$1; next}
 /^Mutant.lean:[0-9]+:[0-9]+: error/ {if(!id[$2])exit 2; if(!seen[id[$2]]++) print "REJECT",id[$2],th[id[$2]],$0}
 END {for(i=1;i<=n;i++) if(!seen[i]) {print "SURVIVED",i,th[i]; bad++}
 print n-bad,"rejected of",n; if(bad) exit 1}' Mutant.map rejection.log
