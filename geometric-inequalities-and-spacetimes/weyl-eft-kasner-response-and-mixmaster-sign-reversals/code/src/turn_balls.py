"""Hamiltonian by weighted homogeneity and on-shell Weyl derivatives."""
import platform
from flint import fmpq as Q, arb, ctx
ctx.threads=1
print('linux-a')
def dot(x,y): return sum(i*j for i,j in zip(x,y))
def tf(x): return [i-sum(x)/3 for i in x]
def r(x):
    return [(x[i]*x[i]-(x[j]-x[l])*(x[j]-x[l]))/2 for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
def B(x,v):
    return [(x[i]*(v[j]+v[l]-2*v[i])+(x[j]-x[l])*(v[j]-v[l]))/2
            for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
def lapse(x,v):
    # w = -r. Delta F / delta w = -M/2 on the trace-free subspace.
    I=range(3)
    R=r(x)
    w=[-t for t in R]
    S=sum(v)
    dx=[2*a*b for a,b in zip(x,v)]
    dR=[x[i]*dx[i]-(x[j]-x[l])*(dx[j]-dx[l]) for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
    e=tf([R[i]+S*v[i]-v[i]**2 for i in I])
    de=tf([dR[i]+sum(w)*v[i]+(S-2*v[i])*w[i] for i in I])
    b=B(x,v)
    db=[a+c for a,c in zip(B(dx,v),B(x,w))]
    X=8*(dot(e,e)-dot(b,b))
    dX=16*(dot(e,de)-dot(b,db))
    Y=-16*dot(e,b)
    dY=-16*(dot(e,db)+dot(b,de))
    J=-16*sum(i*i*i-3*i*j*j for i,j in zip(e,b))
    H=[]
    for op,k,F in [(0,4,J),(1,6,X**2),(2,6,Y**2)]:
        if op==0:
            M=tf([-48*(i*i-j*j) for i,j in zip(e,b)])
            dM=tf([-96*(i*j-a*c) for i,j,a,c in zip(e,de,b,db)])
            L=[96*i*j for i,j in zip(e,b)]
        elif op==1:
            M=[32*X*i for i in e]
            dM=[32*(X*i+dX*j) for i,j in zip(de,e)]
            L=[-32*X*i for i in b]
        else:
            M=[-32*Y*i for i in b]
            dM=[-32*(Y*i+dY*j) for i,j in zip(db,b)]
            L=[-32*Y*i for i in e]
        H.append((k+1)*F-dot(M,R)-dot(L,b)+(dot(w,M)+dot(v,dM)-k*S*dot(v,M))/2)
    return H
for bits in (0,256,512):
    if bits: ctx.prec=bits
    def q(n,d=1):
        a=Q(n,d)
        return arb(a) if bits else a
    def check(a,b):
        global count,wide
        count+=1
        if bits:
            diff=a-b
            if not (diff.contains(0) and abs(diff)<arb(2)**(70-bits)): raise AssertionError(diff)
            wide=max(wide,float(diff.rad()))
        else:
            if not (a==b): raise AssertionError((a,b))
    count=0;wide=0.
    for i in range(129):
        h=q(i,128)
        t=(1-h*h)/(1+h*h)
        for t in [t,-t]:
            a=2*t
            J,X,Y=lapse([8*h/(1+h*h),q(0),q(0)],[a,1-a,4-a])
            check(X+Y,36864*(1280*t**5-3424*t**4+2560*t**3+528*t*t-1420*t+465))
    for ui in [q(1)+q(i,8) for i in range(81)]:
        J,X,Y=lapse([2*ui,q(0),q(0)],[q(0),q(1),ui**2])
        m=ui**2+1/ui**2
        check(J,16*ui**6*(4*m*m-15*m+2))
        check(X,256*ui**8*(-3*m*m+14*m+56))
        check(Y,256*ui**8*(41*m+26))
    ix=lapse([q(4),q(1,100),q(1,100)],[q(0),q(1),q(99,25)])
    for a,b in zip(ix,[q(2223478308876,244140625),q(622628534025436176,152587890625),q(1956623914071895104,152587890625)]):
        check(a,b)
        if not (a>0): raise AssertionError('turn_balls.py check 76')
    print('bits',bits or 'exact Q','equalities',count,'max_radius_float',wide,'PASS')
