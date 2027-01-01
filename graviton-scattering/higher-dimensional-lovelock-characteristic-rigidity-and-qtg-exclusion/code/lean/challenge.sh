#!/usr/bin/env bash
set -euo pipefail
source env.sh
awk '
BEGIN {
  print "import CoreProof\nopen Matrix Polynomial\nnamespace Challenge"
  a["fourth_trace"]="(D-2)-2"; b["fourth_trace"]="(D-2)-1"
  a["full_rank_wave"]="(D-1)-4"; b["full_rank_wave"]="(D-1)-3"
  a["coupled_block"]="288*u"; b["coupled_block"]="287*u"
  a["lovelock_split"]="3*l/8"; b["lovelock_split"]="3*l/7"
  a["tilted_scaling"]="288*a"; b["tilted_scaling"]="289*a"
  a["four_match"]="576*"; b["four_match"]="575*"
  a["two_only"]="72*b"; b["two_only"]="71*b"
  a["reflection_index"]="q=1"; b["reflection_index"]="q=2"
  a["d5_minimal"]="m ≥ 8"; b["d5_minimal"]="m ≥ 9"
  a["exception_order"]="=10"; b["exception_order"]="=9"
  a["partner_budget"]="6 ≤ j"; b["partner_budget"]="7 ≤ j"
  a["intermediate_bound"]="j ≤ 5"; b["intermediate_bound"]="j ≤ 4"
}
/^theorem / {key=$2; keep=(key in a); changed=0}
/^$/ {keep=0}
keep {
  if(!changed && (j=index($0,a[key]))) {
     print key,a[key],"->",b[key] > "challenge_changes.log"
     $0=substr($0,1,j-1) b[key] substr($0,j+length(a[key]))
     changed=1
  }
  print
}
END {print "end Challenge"}' CoreProof.lean AuditProof.lean Bridge.lean > Challenge.lean
test "$(wc -l < challenge_changes.log)" -eq 12
if lean -j2 Challenge.lean > challenge_errors.log 2>&1; then exit 2; fi
awk 'NR==FNR {if ($1=="theorem") {name=$2;decl[name]=1} line[FNR]=name; next}
  /error/ {split($1,f,":"); k=line[f[2]]; if(!(k in decl)) exit 3; fail[k]=1}
  END {n=0; for(k in decl) if(k in fail) n++; print "Distinct proof rejections",n; if(n!=12)exit 4}' Challenge.lean challenge_errors.log
awk 'tolower($0) ~ /unknown identifier|unknown constant|unexpected token|timeout|heartbeats|import failed/ {exit 5}' challenge_errors.log
