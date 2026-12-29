from certificate import *
def close(lines,mix,lam):
    D,H0,*a=map(arb,lines[-18:])
    eps=arb(2)**-34
    assert 0<D<eps and 3<H0<4
    inputs=[x+mix*y for x,y in zip(a,a[8:])]
    val={k:arb(1)/4,s:lam,L:arb(6),**dict(zip(Y,[H0,*inputs]))}
    base=calc(frozen,val)
    width=arb(1)/512
    limit=arb(1)/1024
    cap=arb(2)**18
    lt=rows[1]
    assert abs(calc([lt],val)[0])<limit and abs(inputs[3])<cap
    u=(h+k)**2
    pp=-s*c+2*u*m+(u-s-1)*t
    dj=-(G+1-h*h)*j+G*((L/2-1)*t-2*m+4*h*f)-2*h*u*W
    force=A*pp+s*t+2*dj+4*(B*w+j)
    deriv=[t,B*w+j,V,p+V*h/C,2*h*p+V*h*h/C,dj]
    for e in S.Matrix(deriv)*d-frozen.jacobian(Y)*F:assert S.cancel(e)==0
    assert S.cancel((S.Matrix([lt]).jacobian(Y)*F)[0]-A*lt-d*force)==0
    assert S.cancel(F[2]-lt-d*pp)==0
    for point,sign in [(3,1),(arb('4.01'),-1)]:
        # h=4 has H>0 on the punctured side for this background, use 4.01 instead
        assert sign*calc([H],{**val,z:1+ball(eps),h:arb(point)})[0]>0
    cc,ww,vv,ff,mm,jj=[x+ball(width) for x in base]
    gg=1+val[k]**2
    tt=(ball(limit)-lam*cc-2*jj-4*ww)/(lam-val[k]**2)
    I=1/(1-val[k]**2-lam)
    HH=G+d*h**2+z*s
    psi4=(d*(1-HH)*t-2*d*(j+G*m)-4*G*v+(HH-2)*(4*w+z*s*c))/(4*G**2*z**2)
    for i in range(101):
        ha=3+arb(2*i+1,1)/200
        ma=mm-vv*ha**2*I
        vals={**val,z:1+ball(eps),**dict(zip(Y,[ha,cc,tt,ff-vv*ha*I,ball(cap),ww,jj+gg*ma,vv,ma]))}
        for drift in calc([e/(z*B) for e in deriv],vals):assert eps*abs(drift)<width
        assert all(x>0 for x in calc([-E*2**18-N,-E*2**18+N,-A/1024-d*force,-A/1024+d*force],vals))
        assert calc([z*B+A],vals)[0]>0
        assert calc([force/(z*B+A)],vals)[0]>300
        assert calc([pp+(1-h**2)*t],vals)[0]<250
        assert calc([psi4],vals)[0]<-arb(1)/4
    print("Infinite profile tail: Lt/d < -300, scaled Psi0 < -50, scaled Psi4 < -1/4")
