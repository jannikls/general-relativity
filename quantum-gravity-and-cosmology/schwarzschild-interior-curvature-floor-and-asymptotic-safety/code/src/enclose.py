"""independent integer intervals in areal radius, Cauchy truncation.
All endpoints are integers in units 10^(-100), with directed rounding.
Requires Python 3.8+ for isqrt. Factors m,H normalized as in the accompanying article."""
import sys
from math import isqrt
from fractions import Fraction
from decimal import Decimal as D,getcontext
scale=10**100
getcontext().prec=110
zero=(0,0)
def pt(n):return (n,n)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mulint(a,n):return (a[0]*n,a[1]*n) if n>=0 else (a[1]*n,a[0]*n)
def sub(a,b):return (a[0]-b[1],a[1]-b[0])
def divint(a,n):
    assert n>0
    return (a[0]//n,-(-a[1]//n))
def times(a,b):
    v=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return (min(v)//scale,-(-max(v)//scale))
def divide(a,b):
    assert b[0]>0
    return times(a,(scale**2//b[1],-(-scale**2//b[0])))
def sqrtrange(a):
    assert a[0]>0
    return isqrt(a[0]*scale),isqrt(a[1]*scale)+1
def convolution(x,n):
    # full coefficient for x^2, ignoring x[n] if absent
    v=zero
    for j in range(n+1-len(x), (n+1)//2):
        v=add(v,times(x[j],x[n-j]))
    v=mulint(v,2)
    if n%2==0:v=add(v,times(x[n//2],x[n//2]))
    return v
def horner(x,t):
    v=zero
    for c in reversed(x):v=add(times(v,t),c)
    return v
def fmt(x):return '['+','.join(str(D(v)/scale) for v in x)+']'
# Complex local existence. On |s|<=1/256 both states stay within 1/32.
# Taylor tail bounded by 3 (1/4)^(N+1) / (1-1/4) for |s|<=1/1024.
N=96
err=-(-4*scale//4**(N+1))
def step(u,v,t):
    assert 0<=t[0]<=t[1]<=scale//1024
    assert max(map(abs,u))<=scale*1001//1000 and max(map(abs,v))<=scale*2001//1000
    # F=f(r(1+s))/r^2, D=F', A=-F'', X=F/(1+s)^2, Y=D/(1+s)
    F=[u];D1=[v];X=[u];Y=[v]
    A=[sqrtrange(sub(pt(24*scale),mulint(add(times(u,u),times(v,v)),4)))]
    for j in range(1,N+1):
        F.append(divint(D1[-1],j))
        D1.append(divint(mulint(A[-1],-1),j))
        if j==N:break
        X.append(sub(sub(F[j],mulint(X[j-1],2)),X[j-2] if j>=2 else zero))
        Y.append(sub(D1[j],Y[j-1]))
        resid=add(mulint(add(convolution(X,j),convolution(Y,j)),4),convolution(A,j))
        A.append(divide(mulint(resid,-1),mulint(A[0],2)))
    w=add(pt(scale),t)
    a=divide(add(horner(F,t),(-err,err)),times(w,w))
    b=divide(add(horner(D1,t),(-err,err)),w)
    return a,b
# Explicit rational tests for the analytic bounds in the report.
q=Fraction
d=q(1,256)
B=q(1,32)
h=q(1001,1000);vmax=q(2001,1000)
dx=(B+h*(2*d+d*d))/(1-d)**2
dy=(B+vmax*d)/(1-d)
de=4*(dx*(2*h+dx)+dy*(2*vmax+dy))
assert de<q(11,10) and 24-4*(h*h+vmax*vmax)-de>2
assert 4*((h+B)/(1-d)**4+(vmax+B)/(1-d)**2)<14
assert 6*d<B and 14*d<1
print('analytic bounds',dx,dy,de,'tail each in scale units',err)
r=scale
u=pt(scale);v=pt(2*scale)
for j in range(1,714):
    dr=scale//1024
    u,v=step(u,v,divide(pt(dr),pt(r)))
    r+=dr
    if j%100==0 or j==713:print(j,fmt(u),fmt(v))
    assert add(u,v)[0]>0
a=int(D('1.69640040313204566668063581164957643701946684272859')*scale)
b=a+10**50
for x in (a,b,(a,b)):
    R=x if type(x)==tuple else pt(x)
    w,z=step(u,v,divide(sub(R,pt(r)),pt(r)))
    print('r',fmt(R),'event sign enclosure',fmt(add(w,z)))
    if x==a:assert add(w,z)[0]>0
    if x==b:assert add(w,z)[1]<0
K=divide(pt(96*scale),times(w,w))
print('U',fmt(w),'K',fmt(K))
lo,hi=map(lambda z:int(D(z)*scale),('361.58177731711718340061963257686335241660','361.58177731711718340061963257686335241661'))
assert lo<K[0]<=K[1]<hi
L=q('2.6691178879412572700890886476611397370430')
assert L**6<q(K[0],scale)<=q(K[1],scale)<(L+q(1,10**40))**6
print('PASS K and sixth root')
