"""Write Lean certificates from raw determinants, and inverse witnesses."""
from exact import *
import re
data=read_pencils()
def matrix(m):
    return '!!['+'; '.join(', '.join('('+str(x)+')' for x in r) for r in m)+']'
def inv(A):
    d=det(A)
    return mat(len(A),lambda i,j: Q((-1)**(i+j)*det([r[:i]+r[i+1:] for l,r in enumerate(A) if l!=j]),d))
def invertible(f,key,A):
    n=len(A)
    print(f'def {key} : Matrix (Fin {n}) (Fin {n}) ℚ := {matrix(A)}',file=f)
    print(f'theorem {key}_nonsingular : {key}.det ≠ 0 := by',file=f)
    print(f'  let I : Matrix (Fin {n}) (Fin {n}) ℚ := {matrix(inv(A))}',file=f)
    print('  apply Matrix.det_ne_zero_of_right_inverse (B := I)',file=f)
    print('  ext i j',file=f)
    print(f'  fin_cases i <;> fin_cases j <;> norm_num [{key}, I, Matrix.mul_apply, Fin.sum_univ_succ, Matrix.one_apply]\n',file=f)
with open('Rays.lean','w') as f:
    print('import CoreProof\nopen Matrix\nnamespace Audit\nset_option maxHeartbeats 6000000\n',file=f)
    for name,p in sorted(data.items()):
        D=int(name[0]); k=p['step']
        x=[Q(c)*det(p['A']) for c in p['ratio']][::-1]
        assert all(t.denominator==1 for t in x)
        a=int(x[0]); l=list(map(int,x[1:]))
        m=D*(D-3)+k*len(l)
        print(f'theorem ray_{name} : rayData {D} {k} ({a}) {l} = {m} := by',file=f)
        print('  rw [count_rule _ _ _ _ (by decide) (by decide)]',file=f)
        print('  decide\n',file=f)
    for D in range(4,8):
        d=D-2
        invertible(f,'gram'+str(D),gram(d,profile(d,0)))
        if D<5: continue
        B=data[f'{D}_Z_one']['B']
        ix=Slice(D,unit(D,0)).pairs
        diag=[i for i,(a,b) in enumerate(ix) if a==b]
        off=[i for i in range(len(ix)) if i not in diag]
        assert all(not B[i][j] for i in off for j in range(len(B)) if j!=i)
        invertible(f,'minor'+str(D),[[B[i][j] for j in diag[:-1]] for i in diag[:-1]])
        print(f'theorem offdiag{D} : ({[B[i][i] for i in off]} : List ℤ).prod ≠ 0 := by decide\n',file=f)
    print('end Audit',file=f)
