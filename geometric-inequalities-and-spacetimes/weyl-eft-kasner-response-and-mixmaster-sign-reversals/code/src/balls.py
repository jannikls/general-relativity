"""Rational and Arb checks of tensor, action table and proper-lapse response."""
from guard import archive, files
files('walls.json')
from frame import curvature
from flint import fmpq as Q, arb, ctx
import flint, random, platform, json, sys
ctx.threads=1
print('linux-a',platform.machine(),sys.version.split()[0],flint.__version__,ctx.threads)
walls=json.load(open('walls.json'))
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
for prec in (0,256,512):
    if prec: ctx.prec=prec
    def cast(y):
        return arb(y) if prec else Q(y)
    def check(a,b):
        global count,wide
        count+=1
        if not prec:
            if not (a==b): raise AssertionError((a,b))
        else:
            d=arb(a)-b
            if not (d.contains(0) and abs(d)<arb(2)**(70-prec)): raise AssertionError((a,b,d))
            wide=max(wide,float(d.rad()))
    rng=random.Random(243017)
    count=0
    wide=0.
    for trial in range(24):
        args=[cast(Q(rng.randint(-23,23),rng.randint(9,39))) for _ in range(9)]
        if trial==0: args[3:]=[cast(0)]*6
        if trial==1: args[:6]=[cast(0)]*6
        if trial==2: args[-2:]=[cast(0)]*2
        W,X,Y,J,scal=curvature(args[:3],args[3:6],args[6:])
        powers=[[cast(1)]+[v**i for i in range(1,9)] for v in args]
        for name,val in zip(('J','X2','Y2'),(J,X*X,Y*Y)):
            total=cast(0)
            for key,rows in walls[name].items():
                a=cast(0)
                for row in rows:
                    m=cast(Q(row[-1]))
                    for i,d in enumerate(row[:6]): m*=powers[i][d]
                    a+=m
                for i,d in enumerate(map(int,key.split(','))): a*=powers[i+6][d]
                total+=a
            check(val,total)
    us=[Q(1)+Q(i,32) for i in range(161)]+[Q(1)+Q(1,10**i) for i in range(1,9)]+[Q(10**i) for i in range(1,7)]
    for ii,uu in enumerate(us):
        u=cast(uu)
        D=u*u+u+1
        p=[-u/D,(1+u)/D,u*(u+1)/D]
        z=u**2*(1+u)**2/D**3
        e=[i*(1-i) for i in p]
        T=[(u*u-1)/D**2,-u*(u+2)/D**2,(2*u+1)/D**2]
        A=u**3*(u-1)*(u+1)**3*(u+2)*(2*u+1)/D**5
        W,X,Y,J,scal=curvature(p,[cast(0)]*3,[cast(0)]*3)
        check(X,16*z)
        check(J,48*z*z)
        check(Y,0)
        check(scal,0)
        for k,F,M in [(4,J,[-48*(j*j-dot(e,e)/3) for j in e]),(6,X*X,[32*X*j for j in e])]:
            # Vary in proper time including lapse derivative, then solve spatial Ricci equations.
            pm=dot(p,M)
            rho=((k+1)*F-k*pm/2)/2
            P=[(F+k*((cast(1)/2-2*t)*m+pm/2)-k*(k-1)*m/2)/2 for m,t in zip(M,p)]
            src=[j+(rho-sum(P))/2 for j in P]
            g=sum(src)/(1-k)
            h=[(t*g-j)/k for t,j in zip(p,src)]
            check(rho,-8*z*(4-15*z) if k==4 else -1408*z*z)
            check(g,16*z*(2-9*z)/3 if k==4 else 1152*z*z/5)
            check(sum(P)-rho,(2-k)*F/2)
            check(dot(p,P),(k+1)*rho)
            check(dot(p,h),g-rho)
            check(dot(T,h),(24 if k==4 else -256)*A*dot(T,T))
            if not (rho<0 and g>0): raise AssertionError('balls.py check 72')
            if uu>1:
                if not ((1 if k==4 else -1)*dot(T,h)>0): raise AssertionError('balls.py check 73')
            if k==6:
                if not (h[0]<0 and h[1]>0 and h[2]>0): raise AssertionError('balls.py check 74')
    print('bits',prec or 'exact Q','IX jets',24,'Kasner',len(us),'equalities',count,'max_radius_float',wide,'PASS')

