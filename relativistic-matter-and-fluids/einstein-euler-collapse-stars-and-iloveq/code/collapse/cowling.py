"""Irrotational Cowling l=2 shooting, logarithmic derivative."""
from balls import *
from stars import centres
MR=[('0.19952103583163899375117991763567068842493765465093903993359645053','0.75301596642835719068266710854171267200107852802649055877991736800'),
    ('0.3202656632924888059666065771680959927753790440385088181761','1.80395741327185928502611388339389809303031615907339173887')]
def match(d,om,n,valid=False):
    c,M,R=[B(a)+B(0,'1e-54') for a in (centres[d-1],*MR[d-1])]
    V1=M/R
    def rhs(t,y,back):
        x=1-t if back else t
        u,v,l=y
        z=c*(1-x)
        a=4*B.pi()*z**(2*d-1)
        f=1+z**d
        H=v+a*z**d*u
        A=1/(1-2*x*v)
        g=(3*d-1)*c*z**(d-1)/(A*f*H)
        N=x*A*H
        W=x*A*(a*u-v)
        b=g*(6*A-l*l-(1+2*N-W)*l)
        q=B(2*d-1)*(l-om*u*f**(6-2//d)/((1-2*V1)*H))/f
        U,V=2*u*g-u,(a*u-v)*g-v
        return [-t*U/x,-t*V/x,-t*b/x-q] if back else [U,V,b+x*q/(1-x)]
    def path(back):
        U=2*(3*d-1)*c**d/(1+c**d)/(4*B.pi()*c**(2*d-1)*(B(1)/3+c**d))
        y=[R**2,V1,om*R**2/((1-2*V1)*V1)] if back else [U,4*B.pi()*c**(2*d-1)*U/3,B(2)]
        t=B(0)
        while t<B(1)/2:
            h=min(B(1)/2-t,B(1)/32 if t==0 else min(t/4,B(1)/16))
            y,_=step(lambda s,Y:rhs(s,Y,back),t,h,y,n,[1,1,16],validate=valid)
            t+=h
        return y
    p,q=path(False),path(True)
    if valid:assert all(a.overlaps(b) for a,b in zip(p[:2],q[:2]))
    return p[2]-q[2]
if __name__=='__main__':
    for d in [1,2]:
        M,R=map(B,MR[d-1])
        a,b=map(B,['.6935','.6936'] if d==1 else ['.12654','.12655'])
        f=match(d,a,10)
        for n in [12,16,20,28,38,48,68,82]:
            h=match(d,b,n)
            print(d,n,b.str(55),h.str(6),flush=True)
            a,b,f=b,(b-h*(b-a)/(h-f)).mid(),h

def certify(d,C,M,R):
    for a,s in zip([C,M,R],(centres[d-1],*MR[d-1])):
        assert (B(s)+B(0,'1e-54')).contains(a)
    w=B(['0.693538190160698422878471134071813071684691359408',
         '0.126541093272496541376496691056242647419418555927'][d-1]).mid()
    eps=B('1e-44')
    l,r=match(d,w-eps,98,True),match(d,w+eps,98,True)
    assert l>0 and r<0
    print('Cowling l=2 residuals',l.str(6),r.str(6),'omega^2',(w+B(0,eps)).str(47))
