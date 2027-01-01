#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
mkdir deliberate
cp *.py pencils.json deliberate/
cd deliberate
sed 's/-288\*z/-287*z/' ../check.py >check.py
sed 's/12\*n==/13*n==/' ../span.py >span.py
sed 's/assert minor$/assert minor == 0/' ../planes.py >planes.py
sed 's/(6,6,4,6)/(6,6,4,5)/' ../flags.py >flags.py
echo 'exactdiv([[5]],2)' >>exact.py.tmp
printf '\n' >> exact.py
cat exact.py.tmp >> exact.py
python3 - <<'PY'
import json
p=json.load(open('pencils.json'))
p['4_one_rest']['ratio'][0]='1/3'
json.dump(p,open('invalid','w'))
PY
total=0
for mode in '' -O -OO; do
 for file in exact span planes flags render export check; do
   cp invalid pencils.json
   if test "$file" != exact; then cp ../exact.py exact.py; fi
   if python3 $mode "$file.py" >result 2>&1; then exit 1; fi
   if test -n "$mode"; then grep -q '^RuntimeError: Certification requires assertions' result
   elif test "$file" = render || test "$file" = export; then grep -q '^ValueError: bad determinant ratio' result
   else grep -q '^AssertionError' result; fi
   echo "REJECT ${mode:-normal} $file"
   total=$((total+1))
 done
done
test "$total" -eq 21
echo "PASS $total/21 primary Python failures"
for mode in -O -OO; do
 for file in rebuild geometric space transfer; do
   if python3 "$mode" "$file.py" >result 2>&1; then exit 1; fi
   grep -q '^RuntimeError: Certification requires assertions' result
   echo "REJECT $mode $file"
 done
done
python3 - <<'PY'
import json,copy,pathlib,subprocess
from exact import read_pencils
path=pathlib.Path('pencils.json')
raw=pathlib.Path('../pencils.json').read_text()
cases=json.loads(raw)
key='4_one_rest'
def reject(label,text):
    path.write_text(text)
    try: read_pencils()
    except ValueError: print('REJECT handoff',label)
    else: raise RuntimeError(label)
reject('duplicate','{"4_one_rest":{},'+raw[1:])
for edit in ('del db[key]', 'p["x"]=0','p["step"]=2','p["step"]=True','p["A"].pop()','p["B"][0].pop()','p["A"][0][0]=False','p["ratio"][2]="1234"'):
    db=copy.deepcopy(cases)
    p=db[key]
    exec(edit)
    reject(edit,json.dumps(db))
for file in ('render.py','export.py'):
    result=subprocess.run(['python3',file],capture_output=True)
    assert result.returncode and b'bad determinant ratio' in result.stderr and not result.stdout
    print('REJECT interior integer substitution',file)
path.write_text(raw)
assert len(read_pencils())==45
PY
cd ..
python3 - <<'PY'
from pathlib import Path
import subprocess
src=Path('cases').read_text()
a=src.splitlines(keepends=True)
changes=dict(trailer=src+'incomplete',truncated=''.join(a[:-1]),duplicate=''.join(a[:14]+a[:14]+a[28:]))
for name,i,j,x in [('A',1,0,None),('B',7,0,None),('ratio',13,0,None),('step',0,3,'2'),('n',0,1,'30'),('m',0,2,'0'),('d',0,4,'8'),('tag',0,0,'4_bad'),('denominator',13,0,'1/0')]:
    rows=a.copy()
    h=rows[i].split()
    h[j]=x or str(int(h[j])+1)
    rows[i]=' '.join(h)+'\n'
    changes[name]=''.join(rows)
for name,data in changes.items():
    for check in ('verify','dense'):
        if check=='dense' and name in ('ratio','denominator'):continue
        r=subprocess.run(['./'+check],input=data.encode(),capture_output=True)
        assert r.returncode!=0
        print('REJECT',check,name)
PY
echo 'PASS invalid inputs'
