import mpmath as mp
mp.mp.dps=40
def chk(a,Q,W,shift=0):
    a=mp.mpf(a);Q=mp.mpf(Q);D=1-Q*Q;be=2*Q*Q/D;b=2*Q/D;C=1.5/Q;S0=a*a+Q*Q
    rt=max(mp.polyroots([1,-3,a*a+2*Q*Q,a*a],maxsteps=200,extraprec=200),key=lambda z:mp.re(z)); rt=mp.re(rt)+shift
    De=lambda r:r*r-2*r+S0
    lam=mp.sqrt(C*C+a*a*b*b*W*W+W*W*(rt*rt+a*a)**2/De(rt))
    out=[]
    for l in (lam,-lam):
        al=lambda r:b*W*(r-Q*Q)+1j*(C-l);ga=lambda r:b*W*(r-Q*Q)+1j*(C+l)
        p=lambda r:(4*(r-1)+2j*(-W*(r*r+a*a+be*De(r))))/De(r)-b*W/al(r)
        q=-al(rt)*ga(rt)/De(rt)-(p(rt)/2)**2-mp.diff(p,rt)/2
        out.append(mp.nstr(mp.im(q)/W,8))
    return mp.nstr(rt,8),out
for a,Q in ((0.5,0.5),(0.8,0.5),(0,0.9),(0.3,0.9)):
    print(a,Q,"Im q/w at trap:",[chk(a,Q,W)[1] for W in (1e2,1e4,1e6)],"| off trap (r+0.3):",chk(a,Q,1e6,0.3)[1],flush=True)
