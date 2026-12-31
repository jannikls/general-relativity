"""Independent power series certificate in the norm sum |a_i|, from the supplied data.
Fixed-point integer intervals. No author implementation imported. See the accompanying article."""
import sys,re
from pathlib import Path
from math import isqrt,comb
from decimal import Decimal as D,getcontext
getcontext().prec=110
M=10**100
class I:
    def __init__(self,l,h=None):
        if h is None:self.lo=self.hi=l*M
        else:self.lo=l;self.hi=h
        assert type(self.lo)==type(self.hi)==int and self.lo<=self.hi
    def __add__(a,b):
        if type(b)==int:b=I(b)
        return I(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return I(-a.hi,-a.lo)
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if type(b)==int:
            if b<0:return -a*(-b)
            return I(a.lo*b,a.hi*b)
        t=(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return I(min(t)//M,-(-max(t)//M))
    __rmul__=__mul__
    def __truediv__(a,b):
        if type(b)==int:b=I(b)
        if b.hi<0:return -a/(-b)
        assert b.lo>0,b
        return a*I(M*M//b.hi,-(-M*M//b.lo))
    def __abs__(a):return I(0,max(-a.lo,a.hi))
    def __repr__(a):return f'[{D(a.lo)/M},{D(a.hi)/M}]'
def dec(s):
    v=int(D(s)*M)
    return I(v,v)
def ball(s):
    r=M//2**185+2
    v=dec(s)
    return v+I(-r,r)
def sqrt(z):return I(isqrt(z.lo*M),isqrt(z.hi*M)+1)
def conv(a,b,n):
    return sum((a[j]*b[n-j] for j in range(max(n-len(b)+1,0),min(len(a),n+1))),I(0))
def prod(a,b):return [conv(a,b,j) for j in range(len(a)+len(b)-1)]
def plus(a,b):return [at(a,j)+at(b,j) for j in range(max(len(a),len(b)))]
def times(a,k):return [x*k for x in a]
def at(a,j):return a[j] if 0<=j<len(a) else I(0)
def norm(a):return sum(map(abs,a),I(0))
def low(a):
    t=a[0]
    return I(max(t.lo,-t.hi)-norm(a[1:]).hi,M*1000)
def ev(a,z):
    t=I(0)
    for k in reversed(a):t=t*z+k
    return t
def powers(x,n):
    a=[I(1)]
    for _ in range(n):a.append(a[-1]*x)
    return a
def coef(x,step):
    r=powers(x,4);b=powers(step,4)
    def shift(a,den):
        return [sum((r[j-i]*(comb(j,i)*a[j]) for j in range(i,len(a))),I(0))*b[i]/den for i in range(len(a))]
    return (shift([6,1],2),shift([6,-5],2),shift([36,-36,9],4),
            shift([2160,1665,255,-20],3456),shift([0,270,225,15,-10],1728),
            shift([48,1],384),shift([216,-102,-7],384),shift([0,108,-96,13],768))
def start(x,h,p,origin):
    j,b,d,f,g,l,m,k=(z[0] for z in coef(x,I(1)))
    def rhs(q):return l*p+m*q+((f*p-g*q)/(3*h+j*p)-4*h+2*x*p)*(2*h+b*p+d*q)
    v=rhs(I(0))
    u=(rhs(I(1))-rhs(I(-1)))/2
    w=rhs(I(1))-u-v
    q=-v/u if origin else (-u-sqrt(u*u-4*v*w))/(2*w)
    assert origin or q.hi<0
    return [h,p,q],u+2*w*q
def advance(x,step,state,ind,n):
    # Generate the formal series with division by T in the recurrence.
    h,p,q=([v] for v in state)
    J,B,D2,f,g,l,m,k=coef(x,step)
    R=[x,step]
    T,S,ratio,d=[],[],[],[]
    if ind is not None:k[0]=I(0)
    for i in range(n+1):
        if i:
            h.append(step*p[i-1]/i)
            p.append(step*q[i-1]/i)
        T.append(3*h[i]+conv(J,p,i))
        S.append(2*h[i]+conv(B,p,i)+conv(D2,q,i))
        ratio.append((conv(f,p,i)-conv(g,q,i)-conv(T,ratio,i))/T[0])
        d.append(ratio[i]-4*h[i]+2*conv(R,p,i))
        val=step*(conv(l,p,i)+conv(m,q,i)+conv(d,S,i))
        if ind is not None:
            if i==0:continue
            u=(val-sum(k[j]*(i+1-j)*q[i+1-j] for j in range(2,min(i,3)+1)))/(k[1]*i-step*ind)
            q.append(u)
            S[i]+=D2[0]*u
            d[i]-=g[0]*u/T[0]
            ratio[i]-=g[0]*u/T[0]
        elif i<n:
            q.append((val-sum(k[j]*(i+1-j)*q[i+1-j] for j in range(1,min(i,3)+1)))/(k[0]*(i+1)))
    p.append(step*q[n]/(n+1))
    h.append(step*p[n]/(n+1))
    h.append(step*p[n+1]/(n+2))
    T=plus(times(h,3),prod(J,p))
    S=plus(plus(times(h,2),prod(B,p)),prod(D2,q))
    U=plus(prod(f,p),times(prod(g,q),-1))
    W=plus(prod(l,p),prod(m,q))
    L=plus(times(h,4),times(prod(R,p),-2))
    D0=plus(U,times(prod(L,T),-1))
    res=plus(times(plus(prod(T,W),prod(D0,S)),step),times(prod(prod(k,T),[i*q[i] for i in range(1,n+1)]),-1))
    pivot=n+int(ind is not None)
    assert all(v.lo<=0<=v.hi for v in res[:pivot])
    # Norms in the Banach algebra of absolutely summable coefficients.
    kmin=low(k[1:] if ind is not None else k)
    defect=norm(res[pivot:])/low(T)/kmin
    E=I(0,2*defect.hi//(n+1)+2)
    a=abs(step)/(n+2)
    b=a*abs(step)/(n+3)
    epsT=3*b+norm(J)*a
    epsS=2*b+norm(B)*a+norm(D2)
    epsU=norm(f)*a+norm(g)
    epsL=4*b+2*norm(R)*a
    den=low(T)-epsT*E
    assert den.lo>0
    ratioLip=(epsU+(norm(U)+epsU*E)*epsT/den)/den
    lip=abs(step)/kmin*(norm(l)*a+norm(m)+(ratioLip+epsL)*(norm(S)+epsS*E)
                       +(norm(D0)/low(T)+(ratioLip+epsL)*E)*epsS)
    assert ((n+1)*I(E.hi,E.hi)-defect-lip*E).lo>0,(x,lip,n,E,defect)
    assert T[0].hi+norm(T[1:]).hi+(epsT*E).hi<0
    assert S[0].hi+norm(S[1:]).hi+(epsS*E).hi<0
    def extract(s):
        return [ev(y,s)+I(-z.hi,z.hi) for y,z in zip((h,p,q),(b*E,a*E,E))]
    return extract,lip.hi,E.hi
def audit(name,center,initial,ind,end,sgn,n,origin):
    x=center
    y=initial
    d=I(1)/sgn
    far=I(18)/13
    answer=None
    count=0
    worst=radius=0
    signs=[0,0,0]
    while ((end-x)*sgn).lo>0:
        if not count:mag=I(1)/(1024 if origin else 128)
        else:
            dist=abs(x-center).hi
            w=min(dist//5,M//(140 if origin else 90))
            mag=I(w,w)
        step=sgn*mag
        extract,l,e=advance(x,step,y,ind if not count else None,n)
        worst=max(l,worst)
        radius=max(e,radius)
        z=x+step
        r=x+step*I(0,M)
        h,p,q=extract(I(0,M))
        assert p.hi<0
        T=2*h-r*p
        if origin:
            assert T.lo>8*M//100,(x,T)
            signs[0]+=1
        elif r.hi<18*M//10:
            assert T.lo>0
            signs[0]+=1
        elif r.lo>2*M:
            assert T.hi<0
            signs[2]+=1
        else:
            assert (p-r*q).hi<0
            signs[1]+=1
        y2=extract(I(1))
        if (2*y[0]-x*y[1]).lo>0 and (2*y2[0]-z*y2[1]).hi<0:
            assert answer is None and not origin and sgn==1
            L,H=0,M
            for _ in range(72):
                c=(L+H)//2
                t=I(c,c)
                a,b,_=extract(t)
                F=2*a-(x+t*step)*b
                if F.lo>0:L=c
                elif F.hi<0:H=c
                else:raise ArithmeticError(F)
            s=I(L,H)
            r=x+s*step
            _,p,q=extract(s)
            assert q.lo>0
            pi=dec('3.14159265358979323846264338327950288419716939937510')+I(0,10**50)
            answer=(r,-16*p,64*pi*pi*(1-r/12),(p/q-r)/3)
            for tag,val in zip(['rho','entropy','Weyl','mass'],answer):print(name,tag,val)
        x,y=z,y2
        count+=1
        assert count<500
    print(name,'coverage',center,x,'steps',count,'degrees',n,'positive/decreasing/negative',signs,'worst contraction',D(worst)/M/(n+1),'max tail',D(radius)/M)
    return answer
values=re.findall(r'"(-?\d+\.\d{64})"',Path('data/centers.json').read_text())
for i in range(2):
    H,h,p,P=map(ball,values[6*i:6*i+4])
    label='S'+str(i+1)
    a=I(18)/13
    germ,da=start(a,h,p,False)
    result=audit(label,a,germ,da,a+I(250)/256,1,37,False)
    assert result
    audit(label,a,germ,da,I(5)/4,-1,37,False)
    y,d0=start(I(0),H,P,True)
    audit(label,I(0),y,d0,I(5)/4,1,37,True)
print('PASS both roots')
