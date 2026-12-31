#!/bin/bash
# Run only in replay's temporary work tree.
set -euo pipefail
py=${PY:-python3}
for f in code/*.py; do
 for opt in -O -OO; do
  if "$py" "$opt" "$f" >reason 2>&1; then exit 1; fi
  grep -q 'disabled assertions' reason
  echo "$opt $f refused"
 done
done
if PYTHONOPTIMIZE=1 "$py" code/verify.py >reason 2>&1; then exit 1; fi
grep -q 'disabled assertions' reason
if PYTHONOPTIMIZE=1 bash code/rebuild.sh >reason 2>&1; then exit 1; fi
grep -q 'disabled assertions' reason
test ! -e evidence
cp -R expected evidence
"$py" - <<'PY'
import json,pathlib
p=pathlib.Path('evidence/block_8_4_0.json')
t=json.loads(p.read_text())
t['mixed']['matrix'][0][0]+=1
p.write_text(json.dumps(t))
PY
if "$py" code/verify.py >reason 2>&1; then exit 1; fi
grep -q 'AssertionError' reason
echo 'damaged growth witness refused'
bash code/balls.sh >/dev/null
for test in short long duplicate dangling inaccurate; do
 case "$test" in
  short) tail -n +3 evidence/minors.txt >fault;;
  long) cat evidence/minors.txt evidence/minors.txt >fault;;
  duplicate) awk 'NR==3{$1="block_8_4_0_generic"}1' evidence/minors.txt >fault;;
  dangling) cat evidence/minors.txt >fault; echo extra >>fault;;
  inaccurate) "$py" - <<'PY' >fault
lines=open('evidence/minors.txt').readlines()
for k,line in enumerate(lines):
    if line.startswith("static_14_5 "):
        i,n,d=line.split()
        lines[k]=f'{i} {n} {int(d)+1}\n'
        break
else: raise RuntimeError('missing record')
print(''.join(lines),end='')
PY
  ;;
 esac
 if ./balls fault >reason 2>&1; then exit 1; fi
 grep '^failure' reason
 echo "$test rejected"
done
