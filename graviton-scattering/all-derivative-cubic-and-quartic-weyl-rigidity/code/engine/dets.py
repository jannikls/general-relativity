if not __debug__: raise SystemExit(90)
# Exact data counts over Q.  det(A + x^(1+r) B) with A = Einstein, B = term with 4+2r derivatives; D = 4 + 2(1+r) m, m = degree in eps.
from chardet import *; import functools; random.seed(21); xi=[rq(7)+Q(1,7) for _ in R]; A,cs=E2(xi,-1); X2=sq(xi)
QQ=lambda i,j:4*sum((cs[i][0][p][q]*cs[j][0][q][p] for p in range(6) for q in range(6)),Q(0))            # dC.dC
SS=lambda i,j:sum((eta[a]*eta[b]*cs[i][1][a][b]*cs[j][1][a][b] for a in R for b in R),Q(0)); RR=lambda i,j:cs[i][2]*cs[j][2]
mat=lambda f:[[f(i,j) for j in range(10)] for i in range(10)]; add=lambda *t:[[sum((c*Z[i][j] for c,Z in t),Q(0)) for j in range(10)] for i in range(10)]
MC,MS,MR=mat(QQ),mat(SS),mat(RR); nz=lambda Z:any(x!=0 for r in Z for x in r)
def D(B,r): return 4+2*(1+r)*det_eps(A,add((X2**r*Q(3,7),B))).degree()
print('PART 1: flat space, terms quadratic in curvature')
print(' symbol of C^2 - 2 S^2 + R^2/6 vanishes:',not nz(add((1,MC),(-2,MS),(Q(1,6),MR))))
for r in range(4): print(f' r={r}:  C Box^r C  D={D(MC,r)}   R Box^r R  D={D(MR,r)}   S Box^r S  D={D(MS,r)}   C Box^r C - 2 S Box^r S + R Box^r R/6  D={D(add((1,MC),(-2,MS),(Q(1,6),MR)),r)}')
print('PART 2: C^3 with 2r more derivatives (Box^r on one factor), frozen Weyl tensor')
W=weyl_from_EB(rtf(),rtf()); N=nullw((1,(1,0))); N2=lin((1,N),(1,nullw((-1,(3,4)))))
for nm,w in (('type I',W),('type N',N)):
    F3=form(w,cs,cs,(1,0,0)); T=form(w,cs,cs,(1,Q(-6),Q(1,2))); FS=form(w,cs,cs,(0,1,0)); FR=form(w,cs,cs,(0,0,1))
    print(f' {nm}: tuned symbol C^3 - 6 S S C + r C C/2 vanishes:',not nz(T))
    for r in range(4): print(f'  r={r}: plain D={D(F3,r)}  tuned D={D(T,r)}  only S Box^r S C D={D(FS,r)}  only R Box^r (C.C) D={D(FR,r)}')
print('PART 3: (C.C) Box^r (C.C), frozen')
for nm,w in (('type I',W),('type N',N),('two waves',N2)):
    DM=mix(w); v=[4*sum((DM[p][q]*cs[i][0][q][p] for p in range(6) for q in range(6)),Q(0)) for i in range(10)]; B=[[2*x*y for y in v] for x in v]; print(f' {nm}:',[f'r={r}: D={D(B,r)}' for r in range(4)])
print('PART 4: exceptions.  Einstein-Hilbert in the metric Om(I) g with a conformally covariant scalar I')
DM=mix(W); Y=4*sum((DM[p][q]*DM[q][p] for p in range(6) for q in range(6)),Q(0)); gv=[eta[a] if a==b else Q(0) for a,b in HB]; trh=[eta[a] if a==b else Q(0) for a,b in HB]
cc=[8*sum((DM[p][q]*cs[i][0][q][p] for p in range(6) for q in range(6)),Q(0)) for i in range(10)]                 # two-derivative part of d(C.C)
dot=lambda l:sum((l[i]*gv[i] for i in range(10)),Q(0)); I10=FM(10,10,[int(i==j) for i in range(10) for j in range(10)])
def frame(l): return I10+FM(10,10,[Q(2,5)*gv[i]*l[j] for i in range(10) for j in range(10)])
U=frame(cc); P=U.transpose()*FM(10,10,[x for r in A for x in r])*U; Pr=FM(6,6,[P[i,j] for i in RED for j in RED]); Ar=FM(6,6,[A[i][j] for i in RED for j in RED])
print(' I = C.C: l(g) =',dot(cc),' det frame =',U.det(),' reduced determinant equals the GR one:',Pr.det()==Ar.det(),' operator really has order 6:',any(gv[i]*cc[j]!=0 for i in range(10) for j in range(10)))
dR=[cs[i][2] for i in range(10)]; l1=[Y*Y*dR[i]-Q(3,2)*Y*X2*(cc[i]-Q(1,2)*Y*trh[i]) for i in range(10)]
print(' I = Y^2 R - 3/2 Y Box Y + 9/8 |dY|^2, Y = C.C: l(g) =',dot(l1),' det frame =',frame(l1).det(),' ; control without the 9/8-type balance (Y Box Y only): l(g) =',dot([-Q(3,2)*Y*X2*(cc[i]-Q(1,2)*Y*trh[i]) for i in range(10)])!=0,'(non-zero)')
bad=[a+b for a,b in zip(cc,trh)]; U=frame(bad); print(' control, frame g(tr h + C.dC), not conformally balanced: det frame =',U.det(),'(not 1)')
