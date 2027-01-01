# Kerr greybody / superradiance: s=+2 Teukolsky in-mode, real omega. M=1
import numpy as np, sys, json
from scipy.integrate import solve_ivp
def lam(a,w,l,m,s):
    c=a*w; L=np.arange(max(abs(m),abs(s)),max(abs(m),abs(s))+24); K=len(L); X=np.zeros((K,K))
    F=lambda j: np.sqrt(((j+1)**2-m*m)/((2*j+3)*(2*j+1))*(((j+1)**2-s*s)/(j+1)**2))
    for i,j in enumerate(L):
        X[i,i]=-m*s/(j*(j+1)); 
        if i+1<K: X[i,i+1]=X[i+1,i]=F(j)
    with np.errstate(all='ignore'): M=np.diag(L*(L+1.)-s*(s+1.))-c*c*(X@X)+2*c*s*X
    ev=np.linalg.eigvalsh((M+M.T)/2); E=np.sort(ev)[l-L[0]]; return E+c*c-2*m*c      # Teukolsky lambda = A + a^2w^2-2amw
def Gam(a,w,l,m):
    s=2; la=lam(a,w,l,m,s); sq=np.sqrt(1-a*a); rp=1+sq; rm=1-sq; k=w-m*a/(2*rp)
    # R=Delta^-2 e^{-ik r*} F ; integrate F from horizon: variable r
    D=lambda r:(r-rp)*(r-rm); Kf=lambda r:(r*r+a*a)*w-a*m
    def ode(r,y):
        # Delta R''+ (s+1)(2r-2)R' + ((K^2-2is(r-1)K)/Delta +4isw r - la)R=0
        R,Rp=y; De=D(r); return [Rp,-((s+1)*(2*r-2)*Rp+((Kf(r)**2-2j*s*(r-1)*Kf(r))/De+4j*s*w*r-la)*R)/De]
    # Frobenius: R=(r-rp)^p sum a_n (r-rp)^n, p=-s - i K(rp)/(rp-rm)
    b=rp-rm; p=-s-1j*Kf(rp)/b; N=30; x=np.poly1d([1,0])
    De=x*(x+b); KK=np.poly1d([w,2*rp*w,Kf(rp)]); r_=x+rp; rm1=x+rp-1
    # Delta^2 R'' + (s+1)(2r-2)Delta R' + (K^2-2is(r-1)K+(4iswr-la)Delta)R=0
    c2=(De*De).c[::-1]; c1=((s+1)*2*rm1*De).c[::-1]; c0=(KK*KK-2j*s*rm1*KK+(4j*s*w*r_-la)*De); c0=c0.c[::-1]
    A=[1.+0j]
    ind=lambda q:c2[2]*q*(q-1)+c1[1]*q+c0[0]
    for n in range(1,N):
        t=0
        for j in range(n):
            q=p+j; d=n-j
            t+=A[j]*((c2[2+d]*q*(q-1) if 2+d<len(c2) else 0)+(c1[1+d]*q if 1+d<len(c1) else 0)+(c0[d] if d<len(c0) else 0))
        A.append(-t/ind(p+n))
    x0=.08*b; A=np.array(A); nn=np.arange(N); R=(x0**(p+nn)*A).sum(); Rp=(A*(p+nn)*x0**(p+nn-1)).sum()
    r1=max(40.,25/w); sol=solve_ivp(ode,(rp+x0,r1),[R,Rp],method='DOP853',rtol=1e-12,atol=1e-30); R,Rp=sol.y[:,-1]
    rs=lambda r: r+2*rp/b*np.log((r-rp)/2)-2*rm/b*np.log((r-rm)/2)
    # asymptotic series in: r^-1 e^{-iw r*} sum c_n r^-n ; out: r^-5 e^{iw r*}
    def asym(sg,pw):
        # work with u(r)= e^{sg iw r} r^{q} sum c_n r^-n ; q= pw + sg*2iw
        q=pw+sg*2j*w; al=sg*1j*w; Dc={2:1,1:-2,0:a*a}; D2={}
        for i,u in Dc.items():
            for j,v in Dc.items(): D2[i+j]=D2.get(i+j,0)+u*v
        C1={}; 
        for i,u in {1:2*(s+1),0:-2*(s+1)}.items():
            for j,v in Dc.items(): C1[i+j]=C1.get(i+j,0)+u*v
        K={2:w,0:a*a*w-a*m}; C0={}
        def add(P,Q,f):
            for i,u in P.items():
                for j,v in Q.items(): C0[i+j]=C0.get(i+j,0)+f*u*v
        add(K,K,1); add({1:1,0:-1},K,-2j*s); add({1:4j*s*w,0:-la},Dc,1)
        c=[1.+0j]; M=40
        # operator on r^{e}: D2(al^2+2al e/r+e(e-1)/r^2)+C1(al+e/r)+C0 -> collect powers
        def op(e):
            o={}
            for i,u in D2.items():
                for j,v in {0:al*al,-1:2*al*e,-2:e*(e-1)}.items(): o[i+j]=o.get(i+j,0)+u*v
            for i,u in C1.items():
                for j,v in {0:al,-1:e}.items(): o[i+j]=o.get(i+j,0)+u*v
            for i,u in C0.items(): o[i]=o.get(i,0)+u
            return o
        ops=[op(q-n) for n in range(M+1)]
        assert abs(ops[0][4])<1e-9*max(1,abs(w)) and abs(ops[0][3])<1e-8,(ops[0][4],ops[0][3])
        for n in range(1,M):
            t=sum(c[j]*ops[j].get(3-n+j,0) for j in range(n)); c.append(-t/ops[n][3])
        c=np.array(c); mag=abs(c)*r1**(-np.arange(M*1.)); cut=int(np.argmin(mag))+1; n=np.arange(cut); c=c[:cut]
        ph=np.exp(al*r1); return ph*(c*r1**(q-n)).sum(), ph*((al*c*r1**(q-n)).sum()+(c*(q-n)*r1**(q-n-1)).sum()), mag[cut-1]
    i1=asym(-1,-1); o1=asym(1,-5)
    Bi,Bo=np.linalg.solve(np.array([[i1[0],o1[0]],[i1[1],o1[1]]]),[R,Rp])
    ep=b/(8*rp)
    Bt=b**2             # R -> Bt*Delta^-2 e^{-ik r*}: (r-rp)^-2 = Delta^-2 b^2
    return w**3/(k*(k*k+4*ep*ep)*(2*rp)**3)*abs(Bt/Bi)**2, k     # up to constant fixed by Gamma->1
if __name__=='__main__':
    print('a=0 high w (->const):',[round(Gam(1e-9,w,2,2)[0],8) for w in (.2,.3,.4,.6,.9,1.2)])
    a=.69; OH=a/(2*(1+np.sqrt(1-a*a))); 
    for l,m in ((2,2),(4,4)):
        ws=np.linspace(.03 if m==2 else .25,m*OH*0.9999,120); g=np.array([Gam(a,w,l,m)[0] for w in ws]); i=g.argmin(); print('a=.69',l,m,'mOmH',m*OH,'max amplification Z=%.4e at w=%.4f'%(-g[i],ws[i]))
    for w in (.45,.5282,.6): print('Gamma22(%.4f)'%w,Gam(a,w,2,2)[0],'Gamma44(2w)',Gam(a,2*w,4,4)[0])
    # Schwarzschild check against RWZ (Zerilli) scattering
    from scipy.integrate import solve_ivp
    def rw(w,l=2):
        V=lambda r:(1-2/r)*(l*(l+1)/r**2-6/r**3)
        f=lambda x,y:[y[1],-(w*w-V(y[2].real))*y[0],1-2/y[2].real]
        r0=2+1e-9; s=solve_ivp(f,(0,400+2*20),[1,-1j*w,r0+0j],method='DOP853',rtol=1e-11,atol=1e-13); u,v,_=s.y[:,-1]
        # correct with 1/r terms
        return 1/abs((u-v/(1j*w))/2)**2
    print('RWZ Gamma22(a=0) w=.3,.4:',rw(.3),rw(.4),' Teuk:',Gam(1e-9,.3,2,2)[0],Gam(1e-9,.4,2,2)[0])
