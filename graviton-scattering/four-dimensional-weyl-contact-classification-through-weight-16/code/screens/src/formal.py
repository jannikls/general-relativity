"""Emit Lean input and counterfactual statements from the retained exact data."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import csv,json
from math import lcm
import flint
from flint import fmpz_mat
flint.ctx.threads=1
D=Path('data')
L=Path('lean')
L.mkdir(exist_ok=True)
bundle=json.load(open(D/'screens.json'))
Z={(z['w'],z['m'],z['b']):z for z in bundle}
lines=list(csv.DictReader(open(D/'counts.tsv'),delimiter='\t'))
def name(key):return '_'.join(map(str,key))
def grid(x):return '[\n  '+',\n  '.join(str(row) for row in x)+']'
def witness(rows):
    if not rows:return [],[],1
    inv=fmpz_mat(rows).inv()
    scale=lcm(*(int(x.denominator) for x in inv.entries()))
    u=[[int(x*scale) for x in r] for r in inv.tolist()]
    v=list(map(list,zip(*rows)))
    assert fmpz_mat(u)*fmpz_mat(rows)==scale*fmpz_mat(len(u),len(u),[int(i==j) for i in range(len(u)) for j in range(len(u))])
    return u,v,scale

def emit_matrix(key,tag,rows):
    t=tag+'_'+name(key)
    n=len(rows)
    u,v,d=witness(rows)
    return f"""
def U_{t} : Grid := {grid(u)}
def V_{t} : Grid := {grid(v)}
def D_{t} : ℤ := {d}
theorem verify_{t} : valid {n} U_{t} V_{t} D_{t} = true := by decide +kernel
theorem rank_{t} : (screen ℚ {n} V_{t}).rank = {n} := checked_rank ℚ verify_{t}
theorem kernel_{t} (x : Fin {n} → ℚ) (h : (screen ℚ {n} V_{t}).mulVec x = 0) : x = 0 :=
  checked_kernel ℚ verify_{t} x h
"""
header='''import Core16
namespace W16
set_option maxRecDepth 8192
set_option maxHeartbeats 6000000
'''
if __name__=='__main__':
    text=header
    for key,z in Z.items():
        for label,tag in [('fourth','F'),('augmented','A')]:
            text+=emit_matrix(key,tag,z[label]['rows'])
    (L/'Matrices.lean').write_text(text+'\nend W16\n')
