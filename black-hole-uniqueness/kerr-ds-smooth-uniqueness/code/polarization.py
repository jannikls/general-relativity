import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
from itertools import product,combinations,combinations_with_replacement
I=range(4)
S=[-1,1,1,1]
pairs=list(combinations(I,2))
forms=[[[0]*4 for _ in I] for _ in range(3)]
for B,(a,b,c) in zip(forms,((1,2,3),(2,3,1),(3,1,2))):
    B[0][a]=1; B[a][0]=-1; B[b][c]=-1j; B[c][b]=1j
basis=[[[1,0,0],[0,0,0],[0,0,-1]], [[0,0,0],[0,1,0],[0,0,-1]]]
for i,j in combinations(range(3),2):
    A=[[0]*3 for _ in range(3)]
    A[i][j]=A[j][i]=1
    basis.append(A)
def lift(A,a,b,c,d):
    return -sum(A[i][j]*forms[i][a][b]*forms[j][c][d] for i,j in product(range(3),repeat=2))
def test(x):
    A=[[sum((x[k]+1j*x[5+k])*basis[k][i][j] for k in range(5)) for j in range(3)] for i in range(3)]
    h=x[10]; C={}; R={}
    for a,b,c,d in product(I,repeat=4):
        C[a,b,c,d]=lift(A,a,b,c,d)
        R[a,b,c,d]=C[a,b,c,d].real+h*S[a]*S[b]*((a==c)*(b==d)-(a==d)*(b==c))
    A2=[[sum(A[i][k]*A[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    tr=sum(A2[k][k] for k in range(3))
    D=[[6*h*A[i][j]-6*A2[i][j]+2*(i==j)*tr for j in range(3)] for i in range(3)]
    def f(a,b,c,d):
        return sum(S[p]*S[q]*(R[q,b,p,a]*C[q,p,c,d]+R[q,p,p,a]*C[b,q,c,d]+R[q,c,p,a]*C[b,p,q,d]+R[q,d,p,a]*C[b,p,c,q]) for p,q in product(I,repeat=2))
    for (a,b),(c,d) in product(pairs,repeat=2):
        assert f(a,b,c,d)-f(b,a,c,d)==lift(D,a,b,c,d)
for i,j in combinations_with_replacement(range(11),2): test([int(k in (i,j)) for k in range(11)])
print('wave polynomial, 66 directions x 36 entries, PASS')
