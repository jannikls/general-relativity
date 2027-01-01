# Frequency-domain quadratic transmission with wall: scri-normalised up-modes, exact Green's function. double precision
import numpy as np, sys
from scipy.integrate import solve_ivp
from td import load_src,Vh,CN
src=load_src(); I=1j
def cheb(n):
    x=np.cos(np.pi*np.arange(n+1)/n); c=np.ones(n+1);c[0]=c[-1]=2; c*=(-1.)**np.arange(n+1); X=np.tile(x,(n+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(n+1)); D-=np.diag(D.sum(1)); return x,D
N=44; y1=2/3; xc,Dc=cheb(N); y=(xc+1)*y1/2; D=Dc*2/y1; D2=D@D    # y[0]=y1 (r=3), y[N]=0 scri
fy=1-y
def op(l,s): # on G: psi=e^{su}G(y) (no horizon factor): s y^2 f G' + (y^2/4) f d/dy(y^2 f G') - V G = S  ; divide y^2 f
    return np.diag(y*y*fy/4)@D2+np.diag(s+y*fy/2-y*y/4)@D-np.diag(Vh(l,y))
def hom(l,s):
    A=op(l,s); x=np.linalg.solve(A[1:,:N],-A[1:,N]); return np.append(x,1)   # drop eq at y1, set G(0)=1  -> regular (outgoing) solution
def jets_out(G,s):
    o={0:G}; u=G
    for k in (1,2,3): u=s*u+y*y/4*fy*(D@u); o[k]=u
    w=-fy*(D@G)/4; o[8]=w
    for b in (1,2): w=-(fy/4)*((b+1)*w+y*(D@w)); o[8+b]=w
    return o
def srcy(o): return sum(F(y)*np.ones_like(y)*o[i]*o[j] for (i,j),F in src)      # S/(y^2 f)
xm=3+2*np.log(.5)
def rx(x): 
    from scipy.special import lambertw
    w=np.exp(x/2-1); w=w-w*w if w<1e-9 else lambertw(w).real; return 2*(1+w),w/(1+w)
def Vx(l,yy,f): return yy*yy*f*Vh(l,yy)
def run(w,xend=-60.):
    s=-I*w; S2=2*s; g=hom(2,s); o=jets_out(g,s); Sy=srcy(o); A=op(4,S2)
    h=hom(4,S2); p=np.append(np.linalg.solve(A[1:,:N],Sy[1:]),0)       # particular, scri amplitude 0
    # at fixed t (drop e^{-i w t}): field = e^{-s x} G ; psi_* = e^{-s x}(-s G + f dG/dr*..) ; f d/dr = -(y^2/2) f d/dy
    def cau(G,s): dG=-(y*y/2)*fy*(D@G); e=np.exp(-s*xm); return e*G[0],e*(-s*G[0]+dG[0])
    a=cau(g,s);b=cau(h,S2);c=cau(p,S2)
    def rhs(x,z):
        r,f=rx(x); yy=2/r; q=yy*yy*f; V2=Vx(2,yy,f);V4=Vx(4,yy,f)
        P,Px,H,Hx,C,Cx=z
        # null jets at fixed x with d_t=s : W=(s+dx)/2 , U=(s-dx)/2 ; dx^2 psi=(V2+s^2)psi
        d=1e-0
        W1=(s*P+Px)/2; U1=(s*P-Px)/2
        # dx of V numerically exact via chain: V'(x)= -(y^2/2) f dV/dy
        dV=(Vx(2,yy+1e-6,1-yy-1e-6)-Vx(2,yy-1e-6,1-yy+1e-6))/2e-6*(-(yy*yy/2)*f)
        # recursion: dv W1 = (s+dx)/2 W1 ; W1_x=(s Px+(V2+s^2)P)/2
        W1x=(s*Px+(V2+s*s)*P)/2; U1x=(s*Px-(V2+s*s)*P)/2; W2=(s*W1+W1x)/2; U2=(s*U1-U1x)/2
        VP=V2*P; VPx=dV*P+V2*Px
        # W1xx: use  dx W1 = 2 W2 - s W1  => W2x=(s W1x+W1xx)/2 ; W1xx=(s Pxx+ (V2 P)_x+s^2 Px)/2
        Pxx=(V2+s*s)*P; W1xx=(s*Pxx+VPx+s*s*Px)/2; U1xx=(s*Pxx-VPx-s*s*Px)/2
        W2x=(s*W1x+W1xx)/2; U2x=(s*U1x-U1xx)/2; W3=(s*W2+W2x)/2; U3=(s*U2-U2x)/2
        o={0:P,1:U1,2:U2,3:U3,8:W1/yy**2,9:W2/yy**3,10:W3/yy**4}
        S=q*sum(F(yy)*o[i]*o[j] for (i,j),F in src)
        return [Px,(V2+s*s)*P,Hx,(V4+S2*S2)*H,Cx,(V4+S2*S2)*C+S]
    sol=solve_ivp(rhs,(xm,xend),np.array([*a,*b,*c],complex),method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    def amp(x,F,Fx,s): return (F-Fx/s)/2*np.exp(s*x),(F+Fx/s)/2*np.exp(-s*x)    # out: e^{-s x}, in: e^{+s x}
    out={}
    def at(x):
        z=sol.sol(x); J2,r2=amp(x,z[0],z[1],s); J4,r4=amp(x,z[2],z[3],S2); ao,ai=amp(x,z[4],z[5],S2); return J2,r2,J4,r4,ao,ai
    return at
def smap(a,b): return 11/120*(a+b)+a*b/1080-(a+b)**2/45-a*b*(a+b)/1620+a*b/(a+b)/180
if __name__=='__main__':
    w0=.3736716844180418-.0889623156889357j
    print('LIMIT TO THE QNM: Rq(w)= (quadratic transmission)/(T22^2) in strain normalisation; target R_BH=0.153122627-0.010443911i')
    for d in (0.02,0.01,0.005,0.001,0):
        w=w0+d*1j; J2,r2,J4,r4,ao,ai=run(w,-34.)(-34.); C=-ao/J4; R=CN*(C+smap(-I*w,-I*w)); print('w=w0+%.3fi |J22|=%.2e'%(d,abs(J2)),'Rq=%.8f%+.8fi'%(R.real,R.imag))
    print('REAL FREQUENCIES'); 
    for w in (.25,.3,.35,.3736716844,.4,.45,.5):
        J2,r2,J4,r4,ao,ai=run(w)(-60.); C=-ao/J4; R=CN*(C+smap(-I*w,-I*w)); print('w=%.4f G22=%.5f G44(2w)=%.5f |R22refl|^2+G=%.8f'%(w,1/abs(J2)**2,1/abs(J4)**2,abs(r2/J2)**2+1/abs(J2)**2),'Rq=%.7f%+.7fi |Rq|=%.6f'%(R.real,R.imag,abs(R)))
    print('WALL DEPENDENCE at w=Re w220: source cut at wall r0=2(1+eps), first pass'); w=.3736716844; at=run(w,-60.); z=at(-60.); C0=-z[4]/z[2]
    for e in (1e-1,1e-2,1e-3,1e-4,1e-6,1e-8,1e-10):
        x0=2*(1+e)+2*np.log(e); q=at(x0); 
        # Green function with the 44 homogeneous pair at the wall: outgoing coefficient via Wronskian amplitude at x0
        C=-q[4]/q[2]; print('eps=%.0e x0=%.2f  |C(eps)/C(0)-1|=%.3e  /eps=%.3f'%(e,x0,abs(C/C0-1),abs(C/C0-1)/e))
