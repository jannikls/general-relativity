"""Recheck the rational partition and separators, without the proposal search."""
from pathlib import Path
from hashlib import sha256
from flint import arb, ctx
ctx.prec=220
here=Path(__file__).resolve().parent
def need(test,*context):
    if not test: raise ArithmeticError(*context)

def index(cells,h):
    nneg=0
    rem=arb(0)
    for p,u in cells:
        gap=9*p+h*h*u
        need(p>0 and gap>0,'element bound')
        d=3*h*p*u/gap
        pivot=rem+p/h+d
        need(0 not in pivot,'pivot')
        nneg+=int(pivot<0)
        rem=p/h+d-(p/h-d/2)**2/pivot
    need(0 not in rem,'end pivot')
    return nneg+int(rem<0)

def verify(m,k,l,r,n,s):
    a=(arb(l)/100000).union(arb(r)/100000)
    h=arb(1)/n
    q=arb(9)/25
    L=arb(s)/10000
    c=a*a
    b=1+c
    y=c/q
    t=m*a*(1-c)/(q+c)
    p=m*q*(1-c)/(q+c)
    def bound(P,A,C,end):
        if end:
            need(A>0 and A+P.upper()*C>0,'singular cell')
        else:
            need(P>0,'interior')
            return P.lower(),(A/P+C).lower()
    radial=[]
    for i in range(n):
        x=(i*h).union((i+1)*h)
        x2=x*x
        F=(1-x)*(q*(1-x)*(1+x)**2+x2*(b+2*q+(q-y)*x))
        dF=x*(2*b+x*(-3*(q+b+y)+4*y*x))
        ddF=2*b+x*(-6*(q+b+y)+12*y*x)
        pair=bound(F,dF*dF-q*(t*(1-x2))**2,L-3*ddF/2,i==n-1)
        if pair: radial.append(pair)
    angular=[]
    for i in range(-n,n):
        u=(i*h).union((i+1)*h)
        u2=u*u
        B=(1-u2)*(1-c*u2)
        dB=-2*u*(b-2*c*u2)
        A=(p+a*t*u2+dB)**2
        pair=bound(B,A,3*b-18*c*u2-8*a*t*u-L,i in (-n,n-1))
        if pair: angular.append(pair)
    need(index(radial,h)==0 and index(angular,h)<=k,'index',m,k,l,r)

raw=(here/'tail.log').read_bytes()
header,*data,footer=raw.decode().splitlines()
need(header=='m j_min lo/1e5 hi/1e5 1/h L/1e4' and footer=='PASS 193 cells' and len(data)==193,'inventory')
log=(here/'build.log').read_text()
for name in ('release.log','instrumented.log'):
    need(sha256(raw).hexdigest()+'  '+name in log,'build digest',name)
need(sha256((here/'tail.cpp').read_bytes()).hexdigest()+'  tail.cpp' in log,'source digest')
cells=iter(data)
for m,k,lo,hi in [(8,1,36,90),(10,1,36,90),(12,2,36,76),(12,1,76,90),(16,2,36,82),(16,1,82,90)]:
    start=lo*1000
    while start<hi*1000:
        u,v,l,r,n,s=map(int,next(cells).split())
        need((u,v,l)==(m,k,start) and l<r<=hi*1000 and 2<=n<=1000,'partition')
        verify(m,k,l,r,n,s)
        start=r
need(next(cells,None) is None,'trailing records')
print('PASS 193 cells, six joined strips, angular and radial forms at 220 bits')
