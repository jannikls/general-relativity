#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
host=$1
[[ "$host" =~ ^[a-zA-Z0-9][a-zA-Z0-9_.@-]*$ ]]
w=$(ssh $host 'mktemp -d /tmp/weylcheck.XXXXXXXX')
[[ $w =~ ^/tmp/weylcheck\.[a-zA-Z0-9]+$ ]]
trap 'ssh $host "rm -rf -- $w && test ! -e $w" && echo "exact scratch removed"' EXIT
ssh $host "cd $w && mkdir static"
scp -q *.py job.sh "$host:$w/"
scp -q *.dat ../ideals/*.sing "$host:$w/static/"
ssh $host "cd $w && bash -s" <<'JOB'
set -eu
export OPENBLAS_NUM_THREADS=1 TMPDIR="$PWD"
python3 -m venv v
v/bin/pip install -q sympy==1.14.0 python-flint==0.9.0 passagemath-singular==10.8.17
# Singular can read the rest of the SSH script even on a version probe.
bash job.sh </dev/null
test "$(grep -c '^differentiated system nonzero residuals 0$' logs/regular.log)" -eq 2
test "$(grep -c 'rank before 21 21 after 25 25$' logs/regular.log)" -eq 2
grep -q '^H commutator residuals 14 of 30, first ((0, 1, 1),' logs/regular.log
grep -q '^H commutator residuals 30 of 30, first ((0, 1, 0),' logs/regular.log
cmp static/variable.sing variable.sing
cmp static/constant.sing constant.sing
echo "both Singular inputs identical"
for f in logs/*.log; do echo "BEGIN $f"; cat "$f"; echo "END $f"; done
JOB
