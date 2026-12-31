"""Veronese interpolation of the jet map and a dual-pair phase obstruction."""
from sympy import Matrix, zeros, binomial, symbols, I, conjugate, simplify, Rational, expand
from itertools import combinations_with_replacement
from math import comb
# The rank-1 sextics (1,z)^6 span Sym^6 for seven distinct z.
pairs=list(combinations_with_replacement(range(5),2))
rows=[]
for z in (-4,-2,-1,0,1,3,7):
    for k in range(3):
        row=[]
        for i,j in pairs:
            v=0
            for p,q in set([(i,j),(j,i)]):
                if 0<=p-k<=2:v+=comb(2,p-k)*comb(4,q)*z**(p-k+q)
            row.append(v)
        rows.append(row)
A=Matrix(rows)
eps=Matrix([(-1)**i/binomial(4,i) if i+j==4 else 0 for i,j in pairs])
assert A*eps==zeros(21,1) and A.rank()==14
print("jet contraction",A.shape,"rank",A.rank(),"invariant generator",list(eps))
# Cubic pair tensor. Differentiate (l1.Z)^2 (l2.Z)^2 in two
# directions k_{AA'} = l1_A t1_A' + l2_A t2_A'. The spinor product
# supplies the remaining factor <12>^2.
z1,z2,z3,z4=symbols('z1 z2 z3 z4',complex=True)
z=[z1,z2,z3,z4]
def phase(i,j):
    b=z[j]-z[i]
    return (b/conjugate(b))**4
cross=phase(0,1)*phase(2,3)-phase(0,2)*phase(1,3)
example=simplify(cross.subs(dict(zip(z,[0,1,2+I,3-I]))))
assert example!=0
print("four null directions z=0,1,2+i,3-i, pairing difference",example)
# A general algebraic curvature operator in chiral blocks. Independent
# symmetric tracefree Weyl blocks and an unrestricted off-diagonal block.
def st(p):
    a,b,c,d,e=symbols(p+'0:5')
    return Matrix([[a,b,c],[b,d,e],[c,e,-a-d]])
C=st('a').diag(st('a'),st('b'))
M=Matrix(3,3,symbols('m0:9'))
O=zeros(3)
Phi=O.row_join(M).col_join(M.T.row_join(O))
star=Matrix.diag(I,I,I,-I,-I,-I)
R=symbols('R')
curve=C+Phi+R*Matrix.eye(6)/12
T=star*C
check=expand(((star*curve)**3).trace()+(T*C*C).trace()-3*(T*Phi*Phi).trace()+R*(T*C).trace()/4)
assert check==0
print('oriented cubic Lovelock identity, all 20 curvature coordinates:',check)
