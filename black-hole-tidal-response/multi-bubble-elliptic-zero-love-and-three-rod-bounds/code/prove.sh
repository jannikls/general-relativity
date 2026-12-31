#!/usr/bin/env bash
set -euo pipefail
bash lean-run.sh Certificate.lean > logs/Certificate.log
cat logs/Certificate.log
! grep -Ew 'sorry|admit|axiom|unsafe|partial|native_decide' Certificate.lean || exit 5
awk '/^theorem /{a["\047Audit."$2"\047"]=1} END{for(n in a) print n}' Certificate.lean | sort > names
grep "^'Audit\." logs/Certificate.log | cut -d' ' -f1 | sort | diff names -
test "$(wc -l < names)" -eq 89
awk '/^\x27Audit\./{sub(/^.*\[/,"");gsub(/propext|Quot.sound|Classical.choice|, |\]/,""); if ($0!="" && $0 !~ /does not depend on any axioms/) exit 1}' logs/Certificate.log
if grep -E 'error:|warning:|sorryAx' logs/Certificate.log; then exit 6; fi
echo '89 theorem names and axiom lists checked'
bash mutate.sh
cp Mutants.log logs/Mutants.log
n=0
exec > logs/Live.log
while IFS='|' read -r name old new; do
  echo "LIVE $name $old -> $new"
  awk -v t="$name" -v src="$old" -v dest="$new" '
  /^theorem /{inside=($2==t)}
  inside&&!done&&index($0,src){pos=index($0,src);$0=substr($0,1,pos-1) dest substr($0,pos+length(src));done=1}
  /:= by/{inside=0}
  /^#print/{exit}
  {print}
  END{if(!done)exit 2}' Certificate.lean > Live.lean
  if bash lean-run.sh Live.lean > live.log 2>&1; then exit 3; fi
  cat live.log
  awk -v t="$name" 'NR==FNR{if(/^theorem /)n=$2;loc[FNR]=n;next}
  /: error:/{split($0,b,":"); if(b[1]!="Live.lean"||loc[b[2]]!=t) bad=1; if(/unsolved goals|linarith failed|tactic .* failed/)hit=1}
  END{if(bad||!hit)exit 4}' Live.lean live.log
  n=$((n+1))
done < live.tsv
echo "$n independent single-statement failures localized"
test "$n" = 13
