#!/usr/bin/env bash
set -euo pipefail
P=${P:-python3}
export PYTHONDONTWRITEBYTECODE=1
mkdir negative
for side in A B; do mkdir negative/$side; cp -R "$side/src" "negative/$side/"; done
for change in same_sign wider; do cp -R A/src "negative/$change"; done
cd negative
perl -pi -e 's/15625\*alpha/15626*alpha/' A/src/balls.py
perl -pi -e 's/return q,d\*\(d-c\*e\)/return q,d*(d+c*e)/' A/src/branch.py
perl -pi -e 's/4651406373/4651406371/' A/src/endpoints.py
perl -pi -e 's/16\*s.pi\*J/15*s.pi*J/' A/src/symbolic.py
perl -pi -e 's/X\+h\*c\*a/X-h*c*a/' B/src/bolts.py
perl -pi -e 's/2\*sum\(p\*p/3*sum(p*p/' B/src/harmonic.py
perl -pi -e 's/\+G\*G0\*S\*T/-G*G0*S*T/' B/src/reduction.py
perl -pi -e 's/10976,17161/10977,17161/' B/src/witness.py
perl -pi -e "s/'signed current'/'wrong label'/" B/src/break_fields.py
perl -pi -e 's/4651406372/4651406370/;s/4651406373/4651406371/' same_sign/endpoints.py
perl -pi -e 's/4651406373/4651406374/' wider/endpoints.py
count=0
for entry in 'A/src/balls 256' 'A/src/branch 256' 'A/src/branch exact' 'A/src/mode 256' A/src/symbolic B/src/bolts B/src/harmonic B/src/reduction B/src/witness B/src/break_fields 'same_sign/mode 256' 'wider/mode 256'; do
 read -r name arg <<<"$entry"
 for mode in normal -O -OO; do
  option=$mode; [ "$mode" != normal ] || option=
  rc=0; "$P" -B $option "$name.py" ${arg:-} >out 2>&1 || rc=$?
  test "$rc" = 1
  if [ "$mode" = normal ]; then grep -q '^AssertionError' out; else grep -q '^RuntimeError: verification requires assertions enabled' out; fi
  echo "REJECT $entry $mode rc=$rc $(tail -1 out | cut -c1-150)"
  count=$((count+1))
 done
done
test "$count" = 36
echo 'PASS 36/36'
for name in ../independent/*.py; do
 for mode in -O -OO; do
  rc=0; "$P" -B "$mode" "$name" >out 2>&1 || rc=$?
  test "$rc" = 1
  grep -q '^RuntimeError: verification requires assertions enabled' out
  echo "GUARD $name $mode"
 done
done
