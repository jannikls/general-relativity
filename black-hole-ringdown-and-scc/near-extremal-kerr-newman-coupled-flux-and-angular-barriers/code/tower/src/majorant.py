"""Rigorous local tails for finite-height connection problem. See manuscript."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from flint import acb,arb,acb_mat,ctx
def upper_max(x,y):return max(x.upper(),y.upper())
class Tail:
    peak={}
    def __init__(self,a,b,w,m,ell,N,rp,rm,r,h,kind,g0,g1,g2):
        self.kind=kind
        self.n=N
        self.scale=2*(rp-1) if kind else (abs(r-rp)*abs(r-rm)).sqrt()
        self.dim=2*ell
        self.ratio=arb(0)
        self.big=arb(0)
        self.step=abs(h)
        gap=(r.real**2+max(arb(0),abs(r.imag)-a)**2).sqrt()
        radius=min(gap,rp-rm) if kind else min(gap,abs(r-rp),abs(r-rm))
        rad=arb('.78')*radius
        # Coefficient sums of the two off-diagonal blocks on a larger disk.
        def major(R):
            P=1/(gap-R)
            J=(abs(r)+R)*P**2
            # The compressed spin commutator is a contraction.
            diag=arb((ell-1)*(ell+2)).sqrt()+a*(abs(w)+3*P)
            V=diag+upper_max(6+4*b*(P+J),4*J+2*P)
            U=diag+upper_max(6+4*b*(2*P+J),2*J+P)
            return P,V,U
        _,_,U0=major(arb(0))
        c=(1+U0/N)/(N-1) if kind else arb(1)/N
        while rad>abs(h):
            P,V,U=major(rad)
            inv=1/(rp-rm-rad) if kind else rad/((abs(r-rp)-rad)*(abs(r-rm)-rad))
            g=abs(g0)+rad*(abs(g1)+rad*abs(g2))
            F=3*rad*P+upper_max(rad*V/self.scale,inv*(self.scale*U+g))
            if c*F<1:break
            rad=rad*arb('.94')
        assert rad>abs(h) and c*F<1,(r,abs(h),rad,c*F)
        self.R=rad
        self.ratio=abs(h)/rad
        self.cF=c*F
        self.p=arb(1)
    def observe(self,A,K,B,Z):
        # Each column and spin block uses Euclidean norm.
        def norm(X,Y):
            return max(abs(z).upper() for M in (X,Y) for z in M.entries())
        top=norm(A,K)
        bottom=norm(B,Z)
        self.big=max(self.big,(upper_max(top,bottom*self.scale)*self.p).upper())
        self.p*=self.R
    def inflate(self,A,K,B,Z):
        t=self.dim*self.big*self.ratio**self.n/(1-self.ratio)
        u=max(t.upper(),(t/self.scale).upper())
        worst=Tail.peak.setdefault(self.kind,[arb(0)]*3)
        for j,v in enumerate([self.ratio,self.cF,u]):
            worst[j]=max(worst[j],v.upper())
        delta=acb(arb(0,u),arb(0,u))
        return tuple(acb_mat(X.nrows(),X.ncols(),[z+delta for z in X.entries()]) for X in (A,K,B,Z))
