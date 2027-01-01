if not __debug__: raise SystemExit(90)
# (1) all Ricci completions; (2) closed form of the gradient determinant; (3) controls
from run_grad import *; random.seed(int(sys.argv[1]))
ratio=lambda A,B:(lambda d:d/d[0])(det_eps(A,B))
W=weyl_from_EB(rtf(),rtf()); xi=[rq(7)+Q(1,7) for _ in R]; A,cs=E2(xi,1); FS,FR=form(W,cs,cs,(0,1,0)),form(W,cs,cs,(0,0,1))
def poly_in_beta(k):                                               # coefficient of eps^k for S.S.C + beta r C.C
    xs=range(-4,5); ys=[]
    for b in xs: ys.append(ratio(A,[[FS[i][j]+b*FR[i][j] for j in range(10)] for i in range(10)])[k])
    p=P([0])
    for x,y in zip(xs,ys):
        t=P([1])
        for z in xs:
            if z!=x: t=t*P([Q(-z,x-z),Q(1,x-z)])
        p+=t*y
    return p
ps=[poly_in_beta(k) for k in range(1,7)]
print('S.S.C + beta r C.C: eps^1..eps^6 coefficients, degrees in beta:',[p.degree() for p in ps]); m=lambda p:p/p[p.degree()] if p!=0 else p
print('  eps^2 monic:',m(ps[1]),'  eps^3 monic:',m(ps[2]),'  gcd of all:',__import__('functools').reduce(lambda a,b:a.gcd(b),[p for p in ps if p!=0]))
print('only r C.C: eps^2 coefficient =',ratio(A,FR)[2],' e2(xi)=',e23(W,xi)[0],' ratio',ratio(A,FR)[2]/e23(W,xi)[0])
S2=star(W); FR2=form(S2,cs,cs,(0,0,1)); x,y=rq()+Q(1,5),rq()+Q(1,9); D=lin((x,W),(y,S2)); print('only r C.D (both parities): eps^2/e2(D) =',ratio(A,form(D,cs,cs,(0,0,1)))[2]/e23(D,xi)[0])
# (2)
W1=wave((1,(1,0)),(Q(1),Q(0))); s=set()
for _ in range(8):
    c3,ct=rq()+Q(1,5),rq()+Q(1,9); xi=[rq(6)+Q(1,7) for _ in R]; A2,_=E2(xi,-1); r=ratio(A2,V3([lin((c3,g),(ct,star(g))) for g in W1],xi)); q=Q(-576)*(c3**2+ct**2)*(xi[0]+xi[3])**4/sq(xi); s.add(r==P([1,0,q])**2)
print('one pp-wave: det ratio = (1 - 576 |g|^2 (l.xi)^4/xi^2)^2 at 8 random points:',s)
print('gradient normalisation: C_0101 slope =',W1[1][0][1][0][1],' (l.xi) = xi_0 -+ xi_3')
# general: check N6 = xi^2 * quartic, quartic on several waves nonzero
# (3) controls: 4D-vanishing cubic Lovelock density  C_ab^cd C_cd^ef C_ef^ab - 2 C_a^c_b^d C_c^e_d^f C_e^a_f^b
for _ in range(2):
    W=weyl_from_EB(rtf(),rtf()); up=lambda a,b,c,d:W[a][b][c][d]
    I1=sum((eta[a]*eta[b]*eta[c]*eta[d]*eta[e]*eta[f]*W[a][b][c][d]*W[c][d][e][f]*W[e][f][a][b] for a in R for b in R for c in R for d in R for e in R for f in R if W[a][b][c][d] and W[c][d][e][f]),Q(0))
    I2=sum((eta[a]*eta[b]*eta[c]*eta[d]*eta[e]*eta[f]*W[a][c][b][d]*W[c][e][d][f]*W[e][a][f][b] for a in R for b in R for c in R for d in R for e in R for f in R if W[a][c][b][d] and W[c][e][d][f]),Q(0)); print('Lovelock control: I1 - 2 I2 =',I1-2*I2,' I1 =',I1)
