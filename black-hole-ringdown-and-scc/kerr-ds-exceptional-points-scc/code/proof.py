"""Interval Frobenius transport on truncated jets. All tail tests mandatory."""
if not __debug__: raise RuntimeError("no optimization")
import sys
from pathlib import Path
sys.dont_write_bytecode=True
vendor=Path(__file__).resolve().parent/'.vendor'
sys.path.insert(0,str(vendor))
import flint
assert flint.__version__=='0.9.0' and (not vendor.exists() or Path(flint.__file__).resolve().is_relative_to(vendor))
from flint import acb as C,arb as R,acb_series as S,ctx,acb_mat as Mat
import model
from math import comb
ctx.prec=400
I=C(0,1)
half=R(1)/2
def ball(e,real=False):
    a=R(0,e)
    assert a.contains(e)
    return C(a,0 if real else a)
def size(z):
    assert z.prec>=ctx.cap
    return sum(z[i].abs_upper()*weights[i] for i in range(ctx.cap))
def polyshift(A,x):
    return [sum(A[k]*(comb(k,i)*x**(k-i)) for k in range(i,len(A))) for i in range(len(A))]
def transport(D,start,end,N,real):
    x=start
    initial=True
    for _ in range(500):
        Y,P,V=[polyshift(a,x) for a in D]
        if initial:
            assert Y[0][0].contains(0)
            Y=Y[1:]
        nlag=len(Y)-1
        den=Y[0]
        lo=den[0].abs_lower()-sum(den[i].abs_upper()*weights[i] for i in range(1,ctx.cap))
        if initial:lo-=size(P[0])/N
        assert lo>0
        coef=[(Y[k],P[k-1+int(initial)],V[k-2+int(initial)] if k+int(initial)>=2 else S([0])) for k in range(1,nlag+1)]
        major=[(size(a)+size(b)/N+size(c)/(N*N))/lo for a,b,c in coef]
        step=end-x
        for attempt in range(100):
            eta=sum(v*abs(step)**k for k,v in enumerate(major,1))
            if eta<R('0.76'):break
            step=step*3/4
        else:raise ArithmeticError("step")
        B=[(a*step**k,b*step**k,c*step**k) for k,(a,b,c) in enumerate(coef,1)]
        v=[S([1])] if initial else [value,der*step]
        for n in range(len(v),N+1):
            div=(den*(n-1)+(P[0] if initial else 0))*n
            assert div[0].abs_lower()>0
            v.append(-sum(((a*(n-k-1)+b)*(n-k)+c)*v[n-k] for k,(a,b,c) in enumerate(B,1) if n>=k)/div)
        tail=max(size(w).upper() for w in v[-nlag:])*nlag*eta/(1-eta)
        def widen(w,e):
            assert w.prec>=ctx.cap
            return S([w[j]+ball(e/weights[j],real) for j in range(ctx.cap)])
        value=widen(sum(v),tail)
        der=widen(sum(w*j for j,w in enumerate(v)),tail*(N+nlag/(1-eta)))/step
        if attempt==0:return value,der
        initial=False
        x+=step
    raise ArithmeticError("transport")
def evaluate(s,L,x,c,b,f,N,m=0,par=0,real=True):
    global weights
    weights=[R('0.001')**j for j in range(ctx.cap)]
    d,aa,h,M,kp,kc,km=model.geometry(x,c,f,half)
    sig=s*kc
    a=aa.sqrt()
    Y,P,V=model.radial(x,c,d,aa,h,b,sig,I*m*a*(1+aa*h),L)
    zero=S([0])
    D=([zero]+Y,P,V)
    u,v=transport(D,R(0),(c-1)/2,N,real)
    w,t=transport(D,c-1,(c-1)/2,N,real)
    al,p,l,q,r=model.angular(aa,h,b,-I*a*sig,m,L,I,half)
    A=([S([1]),zero,al-1,zero,-al],[zero,p,zero,l],[q,zero,r])
    y,z=transport(A,R(1),R(0),N,real)
    return (u*t-v*w)*(c-1),y if par else z

def jets(X,f,N,c=R(2),real=True):
    # Coefficients in t with s+t, L+L1*t+L2*t^2. Add t^3 in one variable.
    ctx.cap=6
    s,L,x,b,L1,L2=X
    def go(j):
        return evaluate(S([s,1]),S([L,L1,L2,int(j==1)]),S([x,0,0,int(j==2)]),c,S([b,0,0,int(j==3)]),f,N,real=real)
    base=go(0)
    cols=[go(j) for j in (1,2,3)]
    A=[]; F=[]
    for i,T in enumerate(base):
        D=[[col[i][k+3]-T[k+3] for k in range(3)] for col in cols]
        Dl=D[0]+[C(0),C(0)]
        for k in range(3):
            F.append(T[k])
            A.append([(k+1)*T[k+1]-L1*Dl[k]-2*L2*Dl[k-1],*(r[k] for r in D),Dl[k-1],Dl[k-2]])
    return Mat([[v] for v in F]),Mat(A),base
def matrix_norm(A):
    return max(sum(A[i,j].abs_upper() for j in range(A.ncols())).upper() for i in range(A.nrows()))
def physical(x,c,b,f,s):
    d,aa,h,M,kp,kc,km=model.geometry(x,c,f,half)
    assert 0<x<1<c and b>0 and 0<f<=1 and M>0 and kp>0 and km>0 and kc>0
    return aa.sqrt()/M,((1-f)*h*x*c*d).sqrt()/M,3*h*M*M,M*(h*b).sqrt(),-I*s*kc*M,s.real*kc/km
def start(f):
    if f==1:return list(map(C,['.83149712','.00606995','.69213399','.45413449','-.003758','-.00226']))
    return list(map(C,['.78193233','.003','.73785292','.51474727','-.002','-.001']))
def refine(f):
    X=start(f)
    for N in [120,150,180,230,280,420,590]:
        F,A,T=jets(X,f,N)
        dx=A.solve(F)
        print(N,'correction',matrix_norm(dx).str(5),'cubic',T[0][3].str(8),flush=True)
        X=[(v-dx[i,0]).mid() for i,v in enumerate(X)]
    for v in X:print(v.real.str(55,radius=False))
    return X
if __name__=='__main__':
    for f in (R(1),half):refine(f)
