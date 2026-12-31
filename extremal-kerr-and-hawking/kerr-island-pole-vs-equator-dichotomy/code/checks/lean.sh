set -eu
mkdir scratch
cp formal/Audit.lean orig
cp evidence/mutation_map.tsv map
python3 src/mutate.py
cmp orig formal/Audit.lean
cmp map evidence/mutation_map.tsv
cp formal/*.lean scratch/*.lean .
export LEAN_PATH="$PWD:${LEAN_PATH:?set LEAN_PATH to the Mathlib search path}"
lean --version | grep 'version 4.37.1,'
for x in Isl Kqa Independent; do echo "$x"; lean -o "$x.olean" "$x.lean"; done
lean Audit.lean > audit.log
cat audit.log
lean Controls.lean
echo 'controls OK'
cat map
status=0
lean Mutants.lean > mutants.log 2>&1 || status=$?
cat mutants.log
test "$status" = 1
python3 - <<'PY'
import re,pathlib
read=lambda s:pathlib.Path(s).read_text()
a=read('audit.log')
names=re.findall(r"'([\w.]+)' depends on axioms: \[(.*?)\]",a)
assert len(names)==41 and {x for x,y in names}==set(re.findall('#print axioms (.*)',read('orig')))
assert all(set(y.split(', '))<={'propext','Classical.choice','Quot.sound'} for x,y in names)
errs=list(map(int,re.findall(r'Mutants.lean:(\d+):\d+: error',read('mutants.log'))))
starts=[int(r.split()[0]) for r in read('map').splitlines()]+[10**8]
for i,(l,r) in enumerate(zip(starts,starts[1:])):
 n=sum(l<=e<r for e in errs)
 assert n>0
 print('rejected',i,n)
assert len(starts)==33
print('41 axioms lists checked, 32 control / mutant pairs')
PY
