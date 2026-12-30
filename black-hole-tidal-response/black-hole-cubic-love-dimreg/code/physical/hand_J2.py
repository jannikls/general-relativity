"""Check the hand-derived J=2 evanescent harmonics, norms and overlaps against closed.py (exact in h, then d/dh at 0)."""
import closed as CL
from flint import fmpq
from fractions import Fraction as F
q=fmpq
mul,add,d=CL.mul,CL.add,CL.d
def deriv(f):  # derivative at h=0 of a rational function with f(0)=0
    xs=[q(3*k+1,3) for k in range(14)];ys=[f(x) for x in xs];dg,N,D=CL.ratinterp(xs[:-2],ys[:-2]);assert all(N(x)/D(x)==y for x,y in zip(xs[-2:],ys[-2:])) and N(0)==0;return N[1]/D[0]
# Cartesian-like check in the (zeta,zetabar,z) frame.  quadratic form M given as polynomial q_M=M_ab x^a x^b
r3={(1,1,0,0):q(1),(0,0,2,0):q(1)}
def vec_field(v,h):  # v = linear form v.x  (coefficients lower index): A_a=-w^2 v_a+(h/2)(r^2 v_a - x_a v.x), A_w=w v.x
    va=[{(0,0,0,0):v[a]} if v[a]!=0 else {} for a in range(3)];vx=add(*[(1,mul(CL.Xu[a],va[a])) for a in range(3)])
    U={a:add((-1,mul(CL.OM,va[a])),(h/2,mul(r3,va[a])),(-h/2,mul(CL.X[a],vx))) for a in range(3)};U['w']=vx;return U
def chk(s,J,U,h):
    return all(not any(c!=0 for c in p.values()) for p in CL.conds(s,J,U,h))
h=q(2,7);v=[q(1),q(3),q(2)]
print('vector harmonic satisfies all conditions:',chk('V',2,vec_field(v,h),h))
vv=4*v[0]*v[1]+v[2]*v[2];print('<UU>/(h v^2) ->',deriv(lambda h:CL.inner('V',vec_field(v,h),vec_field(v,h),h))/vv,'(hand 1/5)')
sc=lambda h:{'f':add((1,CL.OM),(-h/3,r3))}
print('scalar harmonic ok:',chk('S',2,sc(h),h),' <YY>/h ->',deriv(lambda h:CL.inner('S',sc(h),sc(h),h)),'(hand 2/15)')
# tensor: h_ij=W_ikjl x^k x^l with W_wawb=M_ab, 3D block = -h KN(P), P=M*? solved exactly below, W_wwww = t(dd-dd), t=-trM/(h-1)
g=[[q(0),q(1,2),q(0)],[q(1,2),q(0),q(0)],[q(0),q(0),q(1)]]
def ten(M,h):
    tr=sum((c*M[a][b] for a,b,c in CL.GI),q(0));P=[[-h*(M[a][b]-g[a][b]*tr/4) for b in range(3)] for a in range(3)];t=-tr/(h-1);U={}
    W=lambda a,c,b,e:g[a][b]*P[c][e]+g[c][e]*P[a][b]-g[a][e]*P[c][b]-g[c][b]*P[a][e]
    for a,b in CL.IDX:
        U[(a,b)]=add((M[a][b],CL.OM),*[(W(a,c,b,e),mul(CL.Xu[c],CL.Xu[e])) for c in range(3) for e in range(3)])
    for a in range(3): U[('c',a)]=add(*[(-M[a][b],CL.Xu[b]) for b in range(3)])
    U['e']=add((t,CL.OM),*[(M[a][b],mul(CL.Xu[a],CL.Xu[b])) for a in range(3) for b in range(3)]);U['f']={(0,0,0,0):-t} if t!=0 else {}
    return U
M=[[q(1),q(2),q(3)],[q(2),q(-1),q(1)],[q(3),q(1),q(5)]]
print('tensor harmonic ok:',chk('T',2,ten(M,h),h))
def sq(A,B): return sum((c*e*A[a][b]*B[x][y] for a,x,c in CL.GI for b,y,e in CL.GI),q(0))
trM=lambda A:sum((c*A[a][b] for a,b,c in CL.GI),q(0))
print('<hh>/h ->',deriv(lambda h:CL.inner('T',ten(M,h),ten(M,h),h)),'(hand (4M:M-2trM^2)/10 =',(4*sq(M,M)-2*trM(M)**2)/10,')')
# overlaps for legs of total charge zero, M restricted to charge 0
import itertools
def hessian(H): return [[ (lambda z:q(z.numerator,z.denominator))(F(d(d(H,a),b).get((0,0,0,0),0))) for b in range(3)] for a in range(3)]
def prod(A,B): # (A g^-1 B)_{ab} symmetrised
    R=[[sum((c*A[a][x]*B[y][b] for x,y,c in CL.GI),q(0)) for b in range(3)] for a in range(3)];return [[(R[a][b]+R[b][a])/2 for b in range(3)] for a in range(3)]
def hB(m): # H with A = x cross grad H in the tide() normalisation
    a=CL.tide('B',2,m);raw=CL.harm(2,m)
    if m: k=next(iter(a[2]));N=a[2][k]/((k[0]-k[1])*CL.Q(raw[k]))
    else: N=a[0][(0,1,1,0)]/CL.Q(raw[(0,0,2,0)]-raw[(1,1,0,0)])
    return {k:F(int((N*CL.Q(v)).p),int((N*CL.Q(v)).q)) for k,v in raw.items()}
hE=lambda m:{k:F(int(v.p),int(v.q)) for k,v in CL.tide('E',2,m).items()}
M0=[[q(0),q(2),q(0)],[q(2),q(0),q(0)],[q(0),q(0),q(5)]]
for m in (0,1,2):
    a,b=hessian(hE(m)),hessian(hE(-m));Z=prod(a,b);t=trM(Z)
    e=deriv(lambda h:CL.vertex('T',2,('E',2,m),('E',2,-m),h,ten(M0,h)));print('EE tensor m',m,e,'hand 4*(-2/15) M:(sym-tr/4) =',4*q(-2,15)*(sq(M0,Z)-trM(M0)*t/4))
    a,b=hessian(hB(m)),hessian(hB(-m));Z=prod(a,b);t=trM(Z)
    e=deriv(lambda h:CL.vertex('T',2,('B',2,m),('B',2,-m),h,ten(M0,h)));print('   BB tensor: value',e,' M:sym',sq(M0,Z),' trM tr',trM(M0)*t)
    e=deriv(lambda h:CL.vertex('S',2,('B',2,m),('B',2,-m),h,sc(h)));print('   BB scalar',e,'hand (up to i^2) -2/15 tr =',q(-2,15)*t)
print('R_T(2,2,2)',CL.RT(2,2,2),'(hand -96/35)  R_V',CL.RV(2,2,2),'(hand -864/35)')
