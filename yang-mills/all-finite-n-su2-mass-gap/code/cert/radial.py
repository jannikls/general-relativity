"""Integer nodal signs and rational trace checks. No external packages."""
from fractions import Fraction as Q
from math import prod,isqrt
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def nodes(m,t,k):
    # Coefficients of f(x/2) in one common denominator.
    # c_j=(-2t c_{j-2} + 10^6 c_{j-3}) / (8*10^6*j*(j+m-2)).
    J=360
    d=[1]+[8000000*j*(j+m-2) for j in range(1,J+1)]
    c=[1,0]
    for j in range(2,J+1):
        c.append(d[j-1]*(-2*t*c[j-2]+(1000000*d[j-2]*c[j-3] if j>2 else 0)))
    D=1
    for j in range(J,0,-1):
        c[j]*=D
        D*=d[j]
    c[0]=D
    last=1
    count=0
    assert 0<t<36000000 and m>=3
    for i in range(1,81):
        r=Q(i,2); E=Q(t,1000000)
        assert 2*r*r*(E+r)<(J+1)*(J+m-1)
        f=g=0
        for j in range(J,-1,-1):
            f=f*i+c[j]
            if r>E:g=g*i+c[j]*(m-1+2*j)
        pad=3*(m-1+2*J+12)*sum(abs(c[j])*i**j for j in range(J-2,J+1))
        assert abs(f)>pad
        s=1 if f>0 else -1
        count+=int(s!=last)
        last=s
        if g*last>pad:
            assert count==k
            return
    raise ValueError("no terminal index")

def bracket(t,k):
    D=10**30
    a=t.numerator*D**k//t.denominator
    if k==2:b=isqrt(a)
    else:
        lo,hi=0,1<<((a.bit_length()+k-1)//k)
        while lo+1<hi:
            mid=(lo+hi)//2
            if mid**k<=a:lo=mid
            else:hi=mid
        b=lo
    assert b**k<=a<(b+1)**k
    return Q(b,D),Q(b+1,D)

def atan(q):
    s=sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(32))
    return s,s+Q(1,65*q**65)
pl,ph=atan(5);ql,qh=atan(239)
pi=(16*pl-4*qh,16*ph-4*ql)

def gammaRatio(m,upper):
    # [Gamma((m+1)/2)/Gamma(m/2)]^2
    v=Q(prod(range(m-1,0,-2)),prod(range(m-2,0,-2))*2)**2
    if m%2==0:return v*pi[upper]
    # Gamma(1)/Gamma(1/2)=1/sqrt(pi), hence undo the common factor 1/2.
    return 4*v/pi[1-upper]

def trace(n,width,levels,upper):
    m=max(3,n);w=Q(width,100)
    C=Q(1,4) if n==2 else Q(n-1,8)
    scale=bracket(C/4,3)[upper]
    def e(h,j):return scale*levels[m+h,j]
    def trial(h,j):
        p=m+h
        mu=bracket(C*gammaRatio(p,1-upper)/w,2)[1-upper]
        a=[1,1+Q(3,2*p),Q(8*p*p+40*p+33,8*p*(p+2))][j]
        return (p+4*j)*w/8+mu*a
    base=Q(9*n,8)
    g,r,t,o,a,p,b=e(0,0),e(0,1),e(0,2),e(2,0),e(4,0),e(4,1),e(8,0)
    A,R,T=[trial(0,i) for i in range(3)]
    H,P=trial(4,0),trial(4,1)
    if n==2:
        u=e(0,3);q=e(2,1)
        assert max(g+t,2*r)<min(g+u,r+t)
        rad=min(g+u,r+t)+4*(g-A)+3*(r-R)+(t-T)
        ang=min(o+e(2,2),2*q)+3*(o-trial(2,0))+q-trial(2,1)
        rest=min(a+p+2*(a-H),2*e(6,0))
    elif n<=21:
        u=e(0,3)
        assert max(2*g+t,g+2*r)<min(2*g+u,g+r+t,3*r)
        assert max(2*g+p,g+r+a)<min(2*g+e(4,2),g+r+p,2*r+a,g+t+a)
        rad=min(2*g+u,g+r+t,3*r)+8*(g-A)+3*(r-R)+(t-T)
        ang=min(2*g+e(4,2),g+r+p,2*r+a,g+t+a)+5*(g-A)+(r-R)+2*(a-H)+(p-P)
        pair=g+2*a
        if n==3:pair=min(g+p+a,r+2*a)+g-A+2*(a-H)
        four=2*g+b
        if n<=6:four=min(2*g+e(8,1),g+r+b)+2*(g-A)+b-trial(8,0)
        rest=min(pair,four,g+a+b,3*a,2*g+e(12,0))
    else:
        rad=min(2*g+t,g+2*r)+5*(g-A)+r-R
        ang=min(2*g+p,g+r+a)+2*(g-A)+a-H
        rest=min(g+2*a,2*g+b)
    vals=[rad-base,ang-base,rest-base]
    if n>2:vals.append(3*o*bracket(Q((n+1)**2,(n-1)**2),3)[upper]-base)
    return vals

def main():
    data=[list(map(int,l.split())) for l in (root/'cert/trials').read_text().splitlines()]
    log=(root/'evidence/gap.log').read_text().splitlines()
    assert data[205]==[0,0,0] and len(data)==265 and len(log)==266 and log[-1]=='gap PASS'
    assert log[205]=='moments 3 through 26 to degree six'
    levels={}
    for (m,j,u),line in zip(data[:205],log):
        tag,*rest=line.split()
        assert tag=='node' and list(map(int,rest[:3]))==[m,j,u] and len(rest)==7
        assert list(map(int,rest[3::2]))==[j,j+1] and all(0<int(i)<=75 for i in rest[4::2])
        levels[m,j]=Q(u,1000000)
        nodes(m,u,j);nodes(m,u+1000,j+1)
    assert set(levels)=={(m,j) for j in range(4) for m in range(3,[69,65,61,22][j])}
    assert all(levels[m,j]<levels[m,j+1] for m,j in levels if (m,j+1) in levels)
    print('410 exact node counts on a separate half grid',flush=True)
    for i,(row,line) in enumerate(zip(data[206:],log[206:]),2):
        n,w,x,gain,room,deg,s,t,u,low,high=row
        p=line.split()
        assert n==i==int(p[1]) and p[0]=='row' and 2<=min(s,t) and room>0
        assert deg==1+(n<=21) and (u>0)==(n<=6)
        assert int(p[2])==x+gain>=1100
        lo,hi=[trace(n,w,levels,b) for b in (0,1)]
        for j,(l,h) in enumerate(zip(lo,hi)):
            k=int(p[3+j])
            assert Q(k-1,10**10)<l<=h<Q(k+1,10**10)
            assert l>Q(x+(room if j<3 else 0),1000)
        if n==2:assert p[6]=='-'
        assert list(map(int,p[7:]))==[3 if deg==2 else 1,2 if n==2 else 3 if deg==2 else 1,int(n<=6),1,low,high]
        if n<=10:
            assert low>10*gain and high>10*x
            if n==2:assert (10*(x+gain))*10**6<12441493304<12441493469<(low+high)*10**6
            if n==3:assert 2*((x+gain)*10**5)**3<189777602**3<189777950**3<2*((low+high)*10**4)**3
        else:assert low==high==0
    print('Every comparison, coefficient and upper check passed')
if __name__=='__main__':main()
