#!/bin/bash
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
lean --version | grep 'version 4.37.1,'
cd formal/lean
export LEAN_PATH="$PWD"
for dir in "${MATH_ROOT:?Set MATH_ROOT to a built mathlib project}"/.lake/packages/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$dir";done
# Independent enumeration includes inherited theorems, even unused ones.
python3 - <<'PY'
if not __debug__: raise SystemExit("Verification requires assertions")
from pathlib import Path
import re
all_names=[]
with open("RefAxioms.lean","w") as out:
 for file in sorted(Path('../../orig/lean').glob('*.lean')):
    print("import",file.stem,file=out)
    s=file.read_text()
    assert file.read_bytes()==Path(file.name).read_bytes()
    assert not re.search(r'\b(axiom|sorry(Ax)?|admit|native_decide|unsafe|opaque|elab|macro|implemented_by)\b',s)
    ns=re.findall(r'^namespace (\w+)',s,re.M)
    assert len(set(ns))<=1
    names=[((ns[0]+'.') if ns else '')+v for v in re.findall(r"^\s*theorem\s+(\S+)",s,re.M)]
    print(file.name,len(names))
    all_names+=names
 assert len(set(all_names))==len(all_names)
 assert sum(s.startswith('Polar.') for s in all_names)==136
 for n in all_names:print("#print axioms",n,file=out)
PY
lean -j2 RefAxioms.lean >../../all_axioms.txt || { tail -20 ../../all_axioms.txt; exit 1; }
python3 - <<'PY'
if not __debug__: raise SystemExit("Verification requires assertions")
import re
want=[s.split()[-1] for s in open('RefAxioms.lean') if s.startswith('#print')]
got=[]
for line in open('../../all_axioms.txt'):
 m=re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])\n",line)
 assert m,line
 if m[2]:assert set(m[2].split(', '))<={'Classical.choice','Quot.sound','propext'}
 got.append(m[1])
assert got==want
print('ALL_AXIOMS',len(got))
PY
cat >Independent.lean <<'LEAN'
import PoleUnion
open Polar
set_option maxHeartbeats 15000000
set_option maxRecDepth 65536
example : (lowRows[59]).l * 557 < 165 * 7400 := by decide +kernel
example : 165 * 7400 < (lowRows[59]).r * 557 := by decide +kernel
example : test 17821822 4 (lowRows[5]) = true := by decide +kernel
example : test 30048988 2 (lowRows[63]) = true := by decide +kernel
example : price 145829095 (extraRows[0]) = true := by decide +kernel
example : price 60494275 (extraRows[24]) = true := by decide +kernel
example : chain 2400 0 (lowRows.set 59 {lowRows[59] with r := 2220}) = true := by decide +kernel
example : chain 3848 2368 (extraRows.set 39 {extraRows[39] with l := 3811}) = true := by decide +kernel
example : (Complete.ledger270.all fun i => decide (8435+i.photon.sum+5*i.neutrino.sum ≤ i.floor ∨ (3700 ≤ i.old.l ∧ 8435+i.photon.sum+400000 ≤ i.floor))) = true := by decide +kernel
example : (Repair.rows.all fun c => decide (752044+c.panels[0]!.debit+c.panels[0]!.photon ≤ c.panels[0]!.basic+c.panels[0]!.added)) = true := by decide +kernel
LEAN
sed -i '14c example : (Repair.rows.all fun c => (c.panels[0]?.map fun r => decide (752044+r.debit+r.photon ≤ r.basic+r.added)).getD false) = true := by decide +kernel' Independent.lean
sed '5s/165/164/;6s/165/168/;7s/17821822/17821823/;8s/30048988/30048989/;9s/145829095/145829094/;10s/60494275/60494274/;11s/2220/2221/;12s/3811/3810/;13s/8435/8436/g;14s/752044/752045/' Independent.lean >Invalid.lean
cat Independent.lean Invalid.lean
lean -j2 Independent.lean >valid.out || { cat valid.out; exit 1; }
test ! -s valid.out
if lean -j2 Invalid.lean >invalid.out;then exit 2;fi
cat invalid.out
test "$(grep -c '^is false$' invalid.out)" = 10
for n in {5..14}; do grep -Eq "^Invalid.lean:$n:[0-9]+: error: Tactic .decide. proved that the proposition" invalid.out; done
echo INDEPENDENT_MUTATIONS_OK
