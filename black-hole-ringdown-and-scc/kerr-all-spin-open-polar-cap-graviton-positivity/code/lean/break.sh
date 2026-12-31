#!/bin/bash
set -eu
cp Controls.in Controls.lean
bash check.sh Controls >controls.log 2>&1
grep 'PASS Controls' controls.log
cp Changes.in Changes.lean
if bash check.sh Changes >diagnostics.log 2>&1; then exit 1; fi
if grep -Ei 'ambiguous term|timeout|heartbeat|panic|unknown identifier|unexpected token|failed to synthesize' diagnostics.log; then exit 2; fi
awk -F '\t' 'NR==FNR{lo[$1]=$2;hi[$1]=$3;order[++n]=$1;next}
  /^Changes.lean:[0-9]+:[0-9]+: error:/{
    split($0,a,":"); for(i=1;i<=n;i++){k=order[i];if(lo[k]<=a[2]&&a[2]<=hi[k]){if(!bad[k])bad[k]=$0;next}}
    print "unexpected error", $0;exit 3
  }
  END{for(i=1;i<=n;i++){k=order[i];if(bad[k]){print k,"REJECTED",bad[k];cnt++}else print k,"UNVERIFIED"}
    print cnt,"of",n,"local rejections"; if(cnt!=n)exit 4}' changes.tsv diagnostics.log
