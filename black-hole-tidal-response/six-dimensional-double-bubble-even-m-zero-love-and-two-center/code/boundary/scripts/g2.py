# split G2 in 7x7; physical 5-grading (timelike reduction of 5D minimal sugra on t,psi) and BPS 5-grading
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as sp
from flint import fmpq, fmpq_mat
Z=lambda: [[0]*7 for _ in range(7)]
def mat(d):
    m=Z()
    for (i,j),v in d.items(): m[i-1][j-1]=v
    return fmpq_mat(7,7,[fmpq(x) for r in m for x in r])
Xa=mat({(1,2):1,(3,4):2,(4,5):1,(6,7):1}); Ya=mat({(2,1):1,(4,3):1,(5,4):2,(7,6):1})
Xb=mat({(2,3):1,(5,6):1}); Yb=mat({(3,2):1,(6,5):1})
br=lambda A,B: A*B-B*A
def tower(X,x,Y,y):
    E=[x]
    for _ in range(3): E.append(br(X,E[-1]))
    return E+[br(E[0],E[3])]
E=tower(Xa,Xb,0,0); F=tower(-1*Ya,-1*Yb,0,0)     # F = Chevalley involution of E
Ha=br(Xa,Ya); Hb=br(Xb,Yb); names=['Ha','Hb','Xa','Fa']+['E%d'%i for i in range(5)]+['F%d'%i for i in range(5)]
Bas=[Ha,Hb,Xa,-1*Ya]+E+F
BM=fmpq_mat(49,14,[Bas[j][i//7,i%7] for i in range(49) for j in range(14)]); assert BM.rank()==14
G=(BM.transpose()*BM).inv()*BM.transpose()
def co(A):
    v=fmpq_mat(49,1,[A[i//7,i%7] for i in range(49)]); c=G*v; assert BM*c==v; return [c[i,0] for i in range(14)]
def el(c):
    A=fmpq_mat(7,7)
    for x,b in zip(c,Bas): A+=fmpq(x)*b
    return A
# closure and gradings
for a in Bas:
    for b in Bas: co(br(a,b))
# theta^vee : grading element h' with [h',E0..3]=1, E4:2, Xa:0
def gr(h,x): 
    c=br(h,x); cx=co(x); cc=co(c); k=[i for i in range(14) if cx[i]!=0][0]; l=cc[k]/cx[k]; assert all(cc[i]==l*cx[i] for i in range(14)); return l
import itertools
A0=[gr(Ha,Xa),gr(Hb,Xa)]; B0=[gr(Ha,Xb),gr(Hb,Xb)]
# a*Ha+b*Hb: alpha->0, beta->1
det=A0[0]*B0[1]-A0[1]*B0[0]; ha=(-A0[1])/det; hb=A0[0]/det
hp=ha*Ha+hb*Hb
if __name__=='__main__':
    print("h' =",ha,'Ha +',hb,'Hb ; grades',[str(gr(hp,x)) for x in E],str(gr(hp,Xa)),[str(gr(hp,x)) for x in F])
# tau = Chevalley involution * (-1)^{grade'}:  E_i<->-F_i (i<4),  E4<->F4,  Xa<->Fa, H->-H
def tau(A):
    c=co(A); d=[-c[0],-c[1],c[3],c[2]]+[-c[9+i] for i in range(4)]+[c[13]]+[-c[4+i] for i in range(4)]+[c[8]]; return el(d)
if __name__=='__main__':
    ok=all(co(tau(br(a,b)))==co(br(tau(a),tau(b))) for a in Bas for b in Bas); print('tau automorphism',ok)
kk=[Xa+tau(Xa)]+[E[i]+tau(E[i]) for i in range(5)]; pp=[Ha,Hb,Xa-tau(Xa)]+[E[i]-tau(E[i]) for i in range(5)]
tr=lambda A,B: sum((A*B)[i,i] for i in range(7))
if __name__=='__main__':
    # split k into two sl2: Casimir-like ad operator on k ; find ideals from generic centraliser: solve [k_i , ...]
    n=6; K=sp.Matrix(6,6,lambda i,j: sp.Rational(int(tr(kk[i],kk[j]).p),int(tr(kk[i],kk[j]).q))); print('trace form on k',K.tolist())
    KK=fmpq_mat(49,6,[kk[j][i//7,i%7] for i in range(49) for j in range(6)]); GK=(KK.transpose()*KK).inv()*KK.transpose()
    ck=lambda A:[(GK*fmpq_mat(49,1,[A[i//7,i%7] for i in range(49)]))[i,0] for i in range(6)]
    S=[[[sp.Rational(str(x)) for x in ck(br(kk[i],kk[j]))] for j in range(6)] for i in range(6)]
    # Killing form of k
    Kil=sp.Matrix(6,6,lambda i,j: sum(S[i][a][b]*S[j][b][a] for a in range(6) for b in range(6))); T=(K.inv()*Kil).applyfunc(sp.nsimplify); print('eigen (Killing/trace) on k:',T.eigenvects())
