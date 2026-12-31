#!/bin/bash
set -euo pipefail
lean=$(command -v lean)
memory=4600
: "${LEAN_PATH:?Provide the compiled Mathlib and dependency search path}"
export LEAN_NUM_THREADS=2
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp proof/{Squeeze,Transverse}.lean "$d/"
cd "$d"
export TMPDIR="$PWD"
"$lean" --version | tee version
grep -Fq 'version 4.37.1' version

! grep -nE '\b(sorry|admit|axiom|unsafe|native_decide)\b' Squeeze.lean || exit 1
"$lean" -j2 -M"$memory" Squeeze.lean 2>&1 | tee out
python3 - <<'PY'
import re
s=open('out').read()
th=re.findall('^theorem (\\w+)',open('Squeeze.lean').read(),re.M)
a=re.findall("'Squeeze.(\\w+)' depends on axioms: \\[(.*?)\\]",s)
assert len(th)==16 and th==[n for n,_ in a] and all(set(x.split(', '))<={'propext','Quot.sound','Classical.choice'} for _,x in a)
assert not re.search('sorryAx|warning:|error:',s)
PY
for pair in '6.379e-9:6.5e-9' '2.619e-8:2.7e-8' '4.927e-6:5e-6' '4.457e-11:4.6e-11' '5.05e-10:5.2e-10' '6.443e-8:6.5e-8' '3.84:3.85' '211:210' '7.53:7.52' '3*α/8:4*α/8' '2.5205e11:2.6e11' '1e-5:1e-6'; do
  echo "Mutation $pair"
  python3 -c 'import sys;s=open("Squeeze.lean").read();a,b=sys.argv[1].split(":");assert a in s;open("Counterfeit.lean","w").write(s.replace(a,b))' "$pair"
  if "$lean" -j2 -M"$memory" Counterfeit.lean > err 2>&1; then echo accepted;exit 1;fi
  cat err
  grep -Eq 'unsolved goals|linarith failed|tactic .linarith. failed' err
  echo REJECTED
done
"$lean" -j2 -M"$memory" Transverse.lean
sed 's/α\/3 < (α-β)/3*α\/8 < (α-β)/' Transverse.lean >Wrong.lean
if "$lean" -j2 -M"$memory" Wrong.lean >err 2>&1; then exit 1;fi
grep -A6 'linarith failed' err
echo REJECTED
