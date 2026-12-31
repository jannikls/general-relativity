#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
host=$1
[[ "$host" =~ ^[a-zA-Z0-9][a-zA-Z0-9_.@-]*$ ]]
w=$(ssh "$host" 'mktemp -d /tmp/weylcompare.XXXXXXXX')
[[ $w =~ ^/tmp/weylcompare\.[a-zA-Z0-9]+$ ]]
trap 'ssh "$host" "rm -rf -- $w && test ! -e $w" && echo "comparison scratch removed"' EXIT
scp -q *.py ../src/*.dat ../ideals/*.sing ../lean/Checks.lean ../results/adapt.log "$host:$w/"
ssh "$host" "cd $w && bash -se" <<'JOB'
set -eu
export OPENBLAS_NUM_THREADS=1 TMPDIR="$PWD" PYTHONUNBUFFERED=1
python3 -m venv v
v/bin/pip install -q sympy==1.14.0 python-flint==0.9.0 passagemath-singular==10.8.17
export SINGULAR=$(find "$PWD/v" -type f -name Singular | head -1)
for item in spin typei leroy ghp expansion kerr balls field; do
  echo "BEGIN $item"
  v/bin/python "$item.py" </dev/null
  echo "END $item"
done
JOB
