"""Outgoing response for reflection-even initial data. Additional 220 probes."""
from stationary import *
def radiation(a,distance):
    md=mode(a,2,2); w=md[0]
    rad=np.array([1+np.sqrt(1-a*a)+distance*np.exp(.81j)])
    X=np.array([-.57,-.23,.23,.57]);r=rad[0]
    f=hertz(a,2,2,md,rad,X,np.array([np.log(distance)+.81j]))
    f/=np.max(abs(f))
    g=kerr(a,np.full(4,r),X)
    z=np.array([1,1,-1,1])
    other=f[::-1]*z[:,None]*z*np.array([1,1,-1,1,-1,1])[:,None,None]
    def scalar(g,h,x):
        S=r*r+(a*x)**2;D=r*r-2*r+a*a;u=np.sqrt(1-x*x)
        n=np.array([r*r+a*a,-D,0,a])/(2*S)
        m=np.array([-1j*a*u,0,-u,-1j/u])/(r-1j*a*x)
        inv=np.linalg.inv(g[0])
        def connection(h,t,p):
            d=np.array([t*h[0],h[1],h[2],p*h[0]])
            return (d.transpose(1,0,2)+d.transpose(1,2,0)-d)*.5
        C=connection(g,0,0);H=connection(h,-1j*w,2j)
        def pair(u,v):
            y=C@v@u;dy=H@v@u
            return y,dy
        def bil(f,g):
            y,d=pair(*f);z,e=pair(*g)
            return d@inv@z+y@inv@e-y@inv@h[0]@inv@z
        def second(u,v,s,t):
            f=lambda p:-1j*w*p[0]+2j*p[3]
            dp=lambda p:h[1]*p[1]+h[2]*p[2]
            dd=f(s)*f(t)*h[0]+f(s)*dp(t)+f(t)*dp(s)+s[1]*t[1]*h[3]+(s[1]*t[2]+s[2]*t[1])*h[4]+s[2]*t[2]*h[5]
            return u@dd@v
        return second(n,m,n,m)-.5*(second(n,n,m,m)+second(m,m,n,n))+bil((n,m),(n,m))-bil((n,n),(m,m))
    ratios=np.array([scalar(u,v,x)/scalar(u,y,x) for u,y,v,x in zip(g,f,other,X)])
    return (1-ratios)/(1+ratios)
if __name__=='__main__':
    out=[]
    for a in [0,.2601,.2605,.263,.5,.68,.7,.7205,.721,.8341,.8346,.835,.84,.845,.8465,.8471,.85,.853,.854,.95,.99]:
        bg=Stationary(a,34 if a<.94 else 37,11 if a<.71 else 14 if a<.94 else 16)
        d=solve(a,2,2,bg,184 if a<.94 else 252,38 if a<.94 else 48)
        ratios=np.r_[radiation(a,115),radiation(a,265)]
        d['psi_spread']=np.max(abs(ratios-ratios.mean()))
        d['response']=d['plus'].copy();d['response'][[1,4]]=d['odd_response']*ratios.mean()
        print(a,d['psi_spread'],d['response'][1],d['response'][4],flush=True)
        out.append(d)
    json.dump(out,open('outgoing.json','w'),default=serial,allow_nan=False)
