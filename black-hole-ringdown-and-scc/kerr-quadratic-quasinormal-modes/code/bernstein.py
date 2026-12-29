"""Exact integer Bernstein subdivision and perturbation tests. No sampling for sign decisions."""
from fractions import Fraction as F
from math import comb,factorial,log,tanh
import json
unit=10**31
def check(b,*msg):
    if not b:raise ArithmeticError(*msg)
def add(a,b):
    v=[0]*max(len(a),len(b))
    for j,x in enumerate(a):v[j]+=x
    for j,x in enumerate(b):v[j]+=x
    return v
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def power(c):
    # Polynomial in x. All coefficients in units of 10^-31.
    p,q=[1],[0,1]
    result=[c[0]]
    for t in c[1:]:
        result=add(result,[t*v for v in q])
        p,q=q,add([0]+[2*v for v in q],[-v for v in p])
    return result
def diff(p):return [k*p[k] for k in range(1,len(p))]
def convert(p):
    # x=2u-1, common denominator n! for degree n Bernstein form.
    n=len(p)-1
    v=[2**i*sum((-1)**(j-i)*comb(j,i)*p[j] for j in range(i,n+1)) for i in range(n+1)]
    f=factorial(n)
    return [sum(v[i]*comb(j,i)*(f//comb(n,i)) for i in range(j+1)) for j in range(n+1)],f
def split(v):
    n=len(v)-1
    left=[];right=[]
    for j in range(n,-1,-1):
        left.append(v[0]<<j);right.append(v[-1]<<j)
        v=[x+y for x,y in zip(v,v[1:])]
    return left,right[::-1]
def isolate(p,scale,e,d):
    v,den=convert(p);den*=scale
    # every leaf classified strictly or merged into a simple-root interval
    n=len(v)-1
    def sign(z,D):
        if min(z)*e.denominator>D*e.numerator:return 1
        if max(z)*e.denominator< -D*e.numerator:return -1
        return 0
    def visit(z,D,j,l):
        sg=sign(z,D)
        if sg:
            yield (F(j,2**l),F(j+1,2**l),sg,0)
            return
        # Derivative in x, not in the local parameter.
        if l>=12:
            dz=[(b-a)*n*(1<<l) for a,b in zip(z,z[1:])]
            direction=1 if min(dz)*d.denominator>2*D*d.numerator else -1 if max(dz)*d.denominator< -2*D*d.numerator else 0
            if direction:
                yield (F(j,2**l),F(j+1,2**l),0,direction)
                return
        check(l<21,'sign not resolved',j,l)
        for t,w in enumerate(split(z)):yield from visit(w,D<<n,2*j+t,l+1)
    blocks=[]
    for a,b,s,t in visit(v,den,0,0):
        if blocks and blocks[-1][2:]==[s,t]:blocks[-1][1]=b
        else:blocks.append([a,b,s,t])
    check(blocks[0][2]*blocks[-1][2]!=0,'endpoint')
    for j,(a,b,s,t) in enumerate(blocks):
        if s:
            if j:check(not blocks[j-1][2],'jump')
        else:
            check(blocks[j-1][2]==-t and blocks[j+1][2]==t,'root test',blocks)
            check((4096*a).denominator==(4096*b).denominator==1,'index precision',a,b)
    return dict(initial=blocks[0][2],roots=[[int(a*4096),int(b*4096),t] for a,b,s,t in blocks if t])
def tail(rho=2):
    # sum k^j rho^-k by factorial moments or the equivalent shift recurrence
    r=F(1,rho)
    m=[]
    for j in range(5):m.append((r**34*34**j+r*sum(comb(j,t)*m[t] for t in range(j)))/(1-r))
    return [4*m[0],4*m[2],4*(m[4]-m[2])/3]
def analyze(coeff,large):
    # Uniform complex C^2 uncertainty, including DCT rounding and node radii.
    e=[F(34*33**(2*j)*2,unit) for j in range(3)]
    if large:e=[a+b for a,b in zip(e,tail())]
    out={}
    for b in ['Y','S']:
        for k in ['dir','mix','total']:
            name=b+'_'+k
            r,i=coeff[name]
            x,y=power(r),power(i)
            f=add(mul(x,x),mul(y,y))
            m=[F(sum((abs(u)+abs(v))*j**(2*h) for j,(u,v) in enumerate(zip(r,i))),unit) for h in range(3)]
            d1=2*(m[0]*e[1]+m[1]*e[0]+e[0]*e[1])
            d2=2*(2*m[1]*e[1]+e[1]**2+m[0]*e[2]+m[2]*e[0]+e[0]*e[2])
            a=isolate(diff(f),unit**2,d1,d2)
            out[name+'_magnitude']=a
            check(a['initial']==-1 and len(a['roots'])==(2 if k=='mix' else 0),'magnitude',name)
            floor=F({'mix':15,'dir':75,'total':90}[k],1000)
            check(r[0]-sum(abs(v) for v in r[1:])>unit*(floor+e[0]),'nonzero',name)
            if k!='mix':
                a=isolate(diff(y),unit,e[1],e[2]);out[name+'_Im_extrema']=a
                check(a['initial']==1 and len(a['roots'])==1,'imag slope',name)
                a=isolate(y,unit,e[0],e[1]);out[name+'_Im_zeros']=a
                check(a['initial']==-1 and len(a['roots'])==(2 if k=='dir' else 0),'imag zeros',name)
    return out
def spins(c):
    for k,v in c.items():
        for l,h,d in v['roots']:
            print(k,*[round(tanh(log(1999)*j/8192),8) for j in [l,h]],d)
if __name__=='__main__':
    print(list(map(float,tail())))
    coeff=json.load(open('records/proof/dct.jsonl'))['coeff']
    for case in [False,True]:spins(analyze(coeff,case))
