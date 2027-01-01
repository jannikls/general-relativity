"""Generate kernel-reduced natural-number test from raw binary64 values only."""
if not __debug__:
    raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import csv
from fractions import Fraction
T=1<<64
def fixed(v):
    x=Fraction(float.fromhex(v))*T
    assert x>0 and x.denominator==1
    return x.numerator
print('''import Mathlib
namespace Census
set_option maxHeartbeats 5000000
set_option maxRecDepth 8192
-- Inputs are exact multiples of 2^-64. Nat monus implements max(0, -A).
def vote (n P a b : Nat) : Nat :=
  let T := 18446744073709551616
  let d := n*n
  let H := P+T-d*T
  let g := (P+T)*(d-1)-H
  let K := d*(T+a)*(T+b)
  let k := a*b
  let active := decide (g*g*k > H*H*K)
  let pos := (K+k)*d*P*H
  let neg := (P+T)*T*d*P*H + (if active then g*g*k+H*H*K else 0)
  let rad := 2*K*H*(d*P+(if active then g else 0))
  let left := (neg-pos)*(neg-pos)*K
  let right := rad*rad*k
  if H=0 ∨ k=0 ∨ n<2 then 999999 else
  if left<right then 1 else if left=right then 999999 else 0
''')
rows=list(csv.reader(open('family.csv')))[1:]
assert len(rows)==1162
from hashlib import sha256
inputs=''.join(','.join(r[:5])+'\n' for r in rows)
assert sha256(('i,n,p.hex,s1sq.hex,s5sq.hex\n'+inputs).encode()).hexdigest()=='fd5bbe296eb57cde6d1d258f61798341082ae0a6c95a3c9787c3e0bad77534d8'
parts=[]
for i in range(0,len(rows),32):
    name='block'+str(i//32)
    parts.append(name)
    print(f'def {name} : Nat :=')
    print('  '+' +\n  '.join('vote %s %d %d %d'%(r[1],*map(fixed,r[2:5])) for r in rows[i:i+32]))
print('def total : Nat := '+' + '.join(parts))
print('theorem exactCensus : total = 581 := by decide +kernel')
print('#print axioms exactCensus\nend Census')
