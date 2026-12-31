set -eu
# Verify the baseline first. Each negative declaration has its own name,
# dependencies remain the passing originals. Record source spans for attribution.
bash check.sh >base.log
cp Cone.lean Broken.lean
echo 'namespace Corner' >> Broken.lean
echo 'set_option maxHeartbeats 1500000' >>Broken.lean
: >spans
while IFS='|' read -r name old new; do
 first=$(wc -l <Broken.lean)
 awk -v n="$name" -v old="$old" -v repl="$new" '
 $1=="theorem" && $2==n {copy=1;sub("theorem " n " ","theorem bad_" n " ")}
 copy && ($1=="def" || $1=="end" || ($1=="theorem" && $2!="bad_" n)) {exit}
 copy {i=index($0,old);if(i && !done){$0=substr($0,1,i-1) repl substr($0,i+length(old));done=1}print}
 END{if(!done)exit 3}
 ' Cone.lean >> Broken.lean
 echo "$name $((first+1)) $(wc -l <Broken.lean)" >>spans
done <changes.tsv
echo 'end Corner' >> Broken.lean
if bash lean.sh Broken.lean >broken.log 2>&1; then exit 4; fi
awk 'BEGIN{FS=" "} NR==FNR {name[++n]=$1;lo[n]=$2;hi[n]=$3;next}
  /error: unsolved goals/ {split($0,b,":"); for(i=1;i<=n;i++)if(b[2]>=lo[i] && b[2]<=hi[i] && b[1]=="Broken.lean")err[i]=$0}
  END{for(i=1;i<=n;i++){if(!err[i]){print name[i],"MISSED";failed++}else print name[i],"REJECT",err[i]} print "rejected",n-failed,"of",n;exit (failed>0)}' spans broken.log
