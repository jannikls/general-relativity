#!/bin/sh
set -eu
. ./lean_env.sh
sed -f mutations.sed Certificate.lean > Mutant.lean
if lean -j2 Mutant.lean > errors 2>&1; then echo 'mutations accepted';exit 1;fi
awk -F: '/^Mutant.lean:[0-9]+:[0-9]+: error/{print $2}' errors > lines
awk 'FILENAME=="lines"{err[$1]=1;next}
FILENAME=="Certificate.lean"{orig[FNR]=$0;next}
$1=="theorem"{nm=$2}
orig[FNR]!=$0 {changed[nm]=FNR;print "MUTATION",nm,FNR,orig[FNR]," -> ",$0}
err[FNR]{bad[nm]=FNR}
END{for(k in changed){if(!bad[k]){print "MISSED",k;exit 1};print "REJECTED",k,"at",bad[k];n++}
print n,"declarations rejected";if(n!=21)exit 1}' lines Certificate.lean Mutant.lean
cat errors
