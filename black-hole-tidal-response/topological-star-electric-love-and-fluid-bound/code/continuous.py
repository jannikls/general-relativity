"""Fresh determinant enclosure in unweighted Euler velocities."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, arb_mat, ctx
import re
from pathlib import Path
ctx.prec=384
ctx.threads=1
print(ctx)
def frac(p,q=100):return A(p)/q
zero=A(0)
unit=A(0,1)
t=frac(60)
def sum_series(vec,x,rho,N,limit):
    assert x>0 and x<rho and limit<N, (x,rho,limit,N)
    fac=A(1)
    width=len(vec[0])
    C=zero
    vals=[zero]*width
    for v in vec:
        C=C.max(fac*sum(abs(a) for a in v))
        fac*=rho
    for v in reversed(vec):
        vals=[x*a+b for a,b in zip(vals,v)]
    q=x/rho
    tail=(10*C*q**(N+1)/(1-q)).abs_upper()
    return [v+unit*tail for v in vals]
def cap(s,i,rho,N,maj):
    # W=D_t w, V=D_t v
    d=1-s
    dm=1+s if maj else d
    sg=1 if maj else -1
    m,j=1-s*rho,1-rho
    L= A(1).max(rho*(3*s/m+2/j+6/j**2+(1+s*rho)/d/j**2)).max(rho*(s/m+6/j**2+18*s*dm/m**3))
    vec=[(A(1-i),zero,A(i),zero)]
    a=b=c=e=f=g=h=k=l=o=zero
    for n in range(1,N+1):
        w,W,v,V=vec[-1]
        a=W+s*a; b=W+b
        c=w+c; e=c+e
        f=v+f; old=g; g=f+g
        h=V+s*h
        k=w+s*k; l=k+s*l; o=l+s*o
        W=(sg*3*s*a+2*b+6*e+(g+sg*s*old)/d)/n
        V=(s*h+6*g+18*s*dm*o)/n
        vec.append((W/n,W,V/n,V))
    w,W,v,V=sum_series(vec,t,rho,N,L)
    arg=1+sg*s*t
    invz=arg/(1-t)
    invtau=sg*(1-t)*arg/(t*d)
    return w,W*invtau,v*invz,V*invtau*invz
def outer(s,i,rho,N,maj):
    # velocity variables w, D_z w, v/z, v_z. Each filter consumes index n-1.
    m,j=1-s*rho,1-rho
    L= A(11).max(1+2*s*rho/m+rho/j+(6/m/j+rho/m**2/j)/10).max(rho/j+(6/m/j+18*s*rho/j)/10)+4
    z=(1-t)/(1-s*t)
    sign=1 if maj else -1
    w=A(i==0)
    vec=[(w,3*sign*w,zero,zero)+(zero,)*4]
    state=[[zero]*9 for _ in range(2)]
    def lower(v,k):
        w,W,u,Q=v
        a,b,c,d,e,f,g,h,j=state[k]
        a=W+s*a; b=W+b
        c=w+s*c; d=c+d
        e=u+s*e; f=e+f; g=f+s*g
        h=Q+h; j=w+j
        state[k]=a,b,c,d,e,f,g,h,j
        return 2*s*a+b+6*(s*c+d)+g, h+6*(s*e+f)+18*s*j
    for n in range(1,N+1):
        e=n-3
        F,G=lower(vec[-1][:4],0)
        U,V=lower(vec[-1][4:],1)
        if n==5:
            p,q=sign*F/5,sign*G/5
            w,u=A(i==1),A(i==2)
            v=(w,2*w+sign*p,u,3*u+sign*q,p,2*p,q,3*q)
        else:
            den=n*(n-5)
            if maj: den=abs(den)
            p=U/den; q=V/den
            a,b=(abs(e),abs(e+1)) if maj else (e,e+1)
            w=(F+(a+b)*p)/den; u=(G+(a+b)*q)/den
            # ordinary derivative coefficients add -log amplitude (majorant adds it)
            v=(w,a*w+sign*p,u,b*u+sign*q,p,a*p,q,b*q)
        vec.append(v)
    y=sum_series(vec,z,rho,N,L)
    log=-((1-t)*(1-s*t)).log() if maj else -z.log()
    scale=((1+s*t)/(1-t))**3 if maj else z**(-3)
    return [(v+log*w)*scale for v,w in zip(y,y[4:])]
def dets(s,N,rho,maj=False):
    a,b=(cap(s,i,frac(77),1800 if maj else 530,maj) for i in range(2))
    c,h,g=(outer(s,i,rho,N,maj) for i in range(3))
    if maj:
        return [24*sum(abs(k) for k in a)*sum(abs(k) for k in b)*sum(abs(k) for k in v)*sum(abs(k) for k in g) for v in (c,h)]
    return [-arb_mat([a,b,c,g]).det(),arb_mat([a,b,h,g]).det()]
def sample():
    z=Path('logs/C-512.log').read_text()
    for a,v in re.findall(r'point (\d+) /100 K (\[.*?\])',z):
        s=frac(int(a))
        p,q=dets(s,1650,frac(96))
        R=p/q
        print(a,R.str(35))
        assert R.overlaps(A(v)) and R.rad()<frac(1,10**30)
def certify(lo,hi,edge,M):
    mid,rad=frac(lo+hi,200),frac(hi-lo,200)
    q=rad/(2*frac(edge-hi))
    assert q<1
    n=32
    while max(M)*2*q**n>frac(1,10**13):n+=2
    angles=[frac(2*i+1,2*n) for i in range(n)]
    N,rho=(320,frac(88)) if hi<=60 else (540,frac(92)) if hi<=80 else (1250,frac(95))
    Y=[dets(mid+rad*a.cos_pi(),N,rho) for a in angles]
    # certify signs via constant Chebyshev coefficient vs entire nonconstant l1 tail
    # subintervals use interval recurrence centered at exact argument (mean value)
    C=[[sum(y*(k*a).cos_pi() for y,a in zip(col,angles))*(2 if k else 1)/n for k in range(n)] for col in zip(*Y)]
    errors=[2*m*q**n for m in M]
    # Multiply interpolant by s^2 exactly in the Chebyshev basis.
    def multiply(c):
        r=[zero]*(len(c)+1)
        for k,b in enumerate(c):
            r[k]+=mid*b
            r[k+1]+=rad*b/2
            r[abs(k-1)]+=rad*b/2
        return r
    p,d=C
    f=multiply(multiply(d))
    P=p+[zero]*2
    targets=[d,[u-frac(17)*v for u,v in zip(P,f)],[frac(28)*v-u for u,v in zip(P,f)]]
    err=[errors[1],errors[0]+errors[1],errors[0]+errors[1]]
    orient=1 if d[0]>0 else -1
    parts=[]
    for a,error in zip(targets,err):
        a=[orient*b for b in a]
        if a[0]>sum(abs(b) for b in a[1:])+error:
            parts.append(1)
            continue
        derivative=sum(k*k*abs(v) for k,v in enumerate(a))
        todo=[(zero,0)]
        count=0
        while todo:
            x,level=todo.pop()
            dx=frac(1,2**level)
            assert level<22
            u,v=A(1),x
            y=a[0]+x*a[1]
            for b in a[2:]:
                u,v=v,2*x*v-u
                y+=b*v
            if y>error+dx*derivative:
                count+=1
            else:
                todo.extend([(x-dx/2,level+1),(x+dx/2,level+1)])
        parts.append(count)
    print('certified',lo,hi,'n',n,'N',N,'orientation',orient,'pieces Q, P-.17s²Q, .28s²Q-P',parts)
    return n
if __name__=='__main__':
    sample()
    total=0
    for edge,tiles,N,rho in [(82,[1,16,32,47,60],600,frac(92)),(91,[60,69,75,80],1300,frac(95)),(94,[80,84,87,89,90],3000,frac(96))]:
        M=[a.abs_upper() for a in dets(frac(edge),N,rho,True)]
        print('disk',edge,'majorants',M)
        for a,b in zip(tiles,tiles[1:]):total+=certify(a,b,edge,M)
    print('PASS independent cover, nodes',total)
