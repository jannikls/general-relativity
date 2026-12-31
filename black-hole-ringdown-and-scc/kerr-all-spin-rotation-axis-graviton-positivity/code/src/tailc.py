# ground state of sector A for all c>=c0 (c0>=12): trial psi=(1+x)^2 e^{cx}, H psi=(6-v)psi, v=2c(1-x), H=Q+6c, dl=1/(2c)
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from flint import arb, ctx
import os;ctx.prec=int(os.environ["BITS"])
def lo(x): return x.lower()
def hi(x): return x.upper()
V0=10;NU=arb(9)/10
def neumann():
    """lam*=2nu+1 is below the 2nd Neumann eigenvalue of -2(v f')'+(v/2)f on [0,V0]: g=1F1(-nu;1;v) decreases (0<nu<1), is negative at V0 and g'/g>1/2 there"""
    g=arb(V0).hypgeom_1f1(-NU,1) if hasattr(arb,'hypgeom_1f1') else None
    if g is None:
        f=lambda a,b,z:arb.hypgeom([a],[b],z)
        g=arb(V0).hypgeom([-NU],[arb(1)])
        g1=-NU*arb(V0).hypgeom([1-NU],[arb(2)])
    else: g1=-NU*arb(V0).hypgeom_1f1(1-NU,2)
    assert g<0 and g1/g>arb(1)/2
    return 2*NU+1,g,g1/g
def tail(c0):
    c0=arb(c0);d=arb(0).union(1/(2*c0));lam,_,_=neumann()
    M0=(1-2*d+3*d*d-3*d**3,1-2*d+3*d*d);M1lo=1-4*d+9*d*d-12*d**3;M2=2-12*d+36*d*d
    vlo=lo(M1lo/M0[1]);var=hi(M2/M0[0]-vlo*vlo);res=var.sqrt()        # <v> in [vlo,1]
    # Q1/(2c) >= min( (1-dl V0/2) lam*-4+4dl , min_{v>=V0} V ) ; the second is >= min(V0/2-4+..., 0) >= -0.4
    dm=1/(2*c0);out=lo(arb(V0)*(2-d*V0)/4-4+2*d*V0+4*d);q1=lo((1-dm*V0/2)*lam-4);assert out>q1 and q1<0
    G=lo(q1+3-(6-vlo)*dm)*2*c0;kap=lo(q1+3-(6-vlo)*dm);assert kap>1                      # gap >= kap*2c for every c>=c0
    qlo=lo(5-var/G);qhi=hi(6-vlo)
    # pole value, L'=5c : |f(1)|/sqrt(2c) <= sqrt((1/(5c)+.4732/(25c^2))/2)*(res+(11c+... )/(2c kap)*res)/sqrt(2c)
    fac=hi(1+(7+(6+arb(0))/c0)/(2*kap))                                  # rho+Lambda = qhat-6c+5c+8c-3.75 <= 7c+6
    err=hi(((1/(5*c0)+arb('.4732')/(25*c0*c0))/2).sqrt()*res*fac/(2*c0).sqrt())
    g=lo((1/hi(M0[1]).sqrt()-err)**2)
    return qlo,qhi,g,kap
if __name__=='__main__':
    print('neumann',[x.str(8) for x in neumann()])
    for c0 in (30,40,80,200,1000): print(c0,[float(x) for x in tail(c0)])
