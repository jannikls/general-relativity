"""Continuous nonresonance test using the 100 linear parent tubes."""
import sys,csv,platform
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'line'))
from chain import readrow,glue,scale,setup,verify,span
from angular import *
from concurrent.futures import ProcessPoolExecutor
def radial(a,w,E,K=None):
    b=(1-a*a).sqrt()
    W=C(0,2)*w; P=(W+(W-C(0,2)*a)/b)
    B=3-2*P; U=4*P+4*W*(1+b)-2
    V=-8*P*W*(1+b)+2*P+2*W*(1+b)+1+W*W*a*a-C(0,8)*a*W-E
    T=-2-2*P-4*W; H=8*P*W+8*W
    eta=C(1,1)
    l=(eta*B+(eta*(3+T)).conjugate())/2
    L=l.real
    M=plus(1+abs(l)**2/2+abs(eta)/2*(1+abs(B-2)/2+abs(2+2*T+H)+abs(H)))
    gap=(-4*eta*b*W).real.lower()
    cost=plus(1+abs(L)+2*M+(eta*V).real)
    check(gap>0,'gap')
    if K:
        c=2*a*w
        check(R(3)*((K+4)*(K+5)-2)/4>cost+gap+abs(eta)*abs(c)*(4+abs(c)),'high coercivity')
        return
    if cost<0:return 0
    p,u,v,t,h=map(lambda z:z.mid(),(B,U,V,T,H))
    r=C(0); e=R(0)
    for n in range(2500):
        A=(n+1)*(n+p)
        G=n*n+n*t+h
        D=2*n*n-n*u-v-G*r
        # Centered residual of the forward Riccati step.
        z=(A/D).mid()
        d=n*(U-u)+(V-v)+(n*(T-t)+(H-h))*r
        den=abs(D).lower()-mag(d)-mag(n*n+n*T+H)*e
        if not den>0:raise ArithmeticError('pivot',n,den)

        # The intervals are evaluated about the exact midpoint coefficients.
        rest=(n+1)*(B-p)+z*d
        y=(A-z*D)+rest
        e=plus((mag(y)+mag(z)*mag(n*n+n*T+H)*e)/den)
        r=z
        N=n+1
        if (gap*N>cost and n*n+L*n+M>(eta*(N*N+N*T+H)*pad(r,e)).real):return N
    raise ArithmeticError('cutoff')
def worker(k):
    ctx.prec=128
    row=list(csv.reader(open('line/path0.csv')))[k]
    B=readrow(row)
    l,u,a,w,E,p,q,g,r,t,Q,b=B
    if k:glue(readrow(list(csv.reader(open('line/path0.csv')))[k-1]),B)
    N,j,J=map(int,row[2:5])
    h=abs(span(R(l)/scale,R(u)/scale)-a).upper()
    for _ in range(2):
        r=plus(r*Q*R('1.001')); t=plus(t*b*R('1.001'))
        X,V=setup((a,h,w,E,p,q,g,r,t))
        Q,b=verify(X,V,N,j,J)
    # Split the parameter while retaining the refined tube.
    def part(left,right,depth=0):
        spin=span(R(left)/scale,R(right)/scale)
        omega=pad(w+p*(spin-a),r*Q)
        try:
            K=16
            modes=eig(4,2*spin*omega,32,K)
            for ii,(ev,_,_) in enumerate(modes):
                check(ev.real>=(0 if ii==0 else modes[ii-1][0].real.upper()),'separation')
            cut=[radial(spin,omega,ev) for ev,_,_ in modes]
            radial(spin,omega,C(0),K)
            # If T v = 0, the spherical low part of v is small.
            U=Mat([v[:K] for _,v,e in modes]).inv()
            norm=(max(sum(mag(z) for z in row) for row in U.tolist())*max(sum(mag(z) for z in row) for row in U.transpose().tolist())).sqrt()
            err=sum(e**2 for _,v,e in modes).sqrt()
            off=sum(mag(z)**2 for _,v,e in modes for z in v[K:]).sqrt()
            check(norm*(err+off)<R('.5'),'angular complement',norm,err,off)
            return [(left,right,*cut)]
        except ArithmeticError as ex:
            if depth>=6:raise ArithmeticError(k,left,right,ex)
            m=(left+right)//2
            return part(left,m,depth+1)+part(m,right,depth+1)
    return part(l,u)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    tests=list(map(int,sys.argv[1:])) or list(range(100))
    with ProcessPoolExecutor(1) as pool:
        for i,v in zip(tests,pool.map(worker,tests)):
            for r in v: print(i,*r,sep=',',flush=True)
