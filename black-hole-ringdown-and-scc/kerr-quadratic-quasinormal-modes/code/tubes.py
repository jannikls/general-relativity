"""Signed-spin extension of linear path zero. Original files used only as inputs."""
from panels import *
import json
from chain import inside
from pathlib import Path
from models import *
from angular import eig,guess
def unpack(r):
    def entry(z):return span(R(z[0])/10**34,R(z[1])/10**34)
    return C(*map(entry,r['w'][:2]))
def member(tube,d):
    l,u,a,w,E,p,q,g,r,t,*_=tube
    s=R(d['spin']); y=unpack(d)
    e=eig(2,s*y,36,1)[0][0]
    h=y-w-p*(s-a)
    check(abs(h)<r and abs(e-E-q*(s-a)-g*h)<t,'sample membership',s)
def main():
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=144
    rows=[r for r in map(json.loads,open('spins.jsonl')) if float(r['spin'])<=0]
    values=[(R(r['spin']),unpack(r)) for r in rows]
    def seed(a):
        v=sorted(values,key=lambda z:float(abs(z[0]-a)))[:9]
        y=C(0)
        for k,(b,w) in enumerate(v):
            for j,(c,_) in enumerate(v):
                if k!=j:w=w*(a-c)/(b-c)
            y+=w
        return y.mid()
    def trace(l,u):
        a=(R(l+u)/(2*scale)).mid();h=abs(span(R(l)/scale,R(u)/scale)-a).upper()
        w=seed(a)
        delta=R('1e-7')
        p=((seed(a+delta)-seed(a-delta))/(2*delta)).mid()
        def lam(c):return guess(2,c,18)
        A=lam(a*w)
        d=((lam(a*w+delta)-lam(a*w-delta))/(2*delta)).mid()
        q=(d*(w+a*p)).mid();g=(d*a).mid()
        N=round(740/float((1-a*a).sqrt()))
        for factor in ['.65','1.5','3','6']:
            r=(R(factor)*h**2).mid();t=12*r
            X,V=setup((a,h,w,A,p,q,g,r,t))
            try:
                Q,b=verify(X,V,N,0,85)
                if Q<R('.48') and b<R('.55'):break
            except AssertionError:pass
        else:
            if u-l<1000000:raise ValueError('failed',l,u)
            x=(l+u)//2
            return trace(l,x)+trace(x,u)
        return [(l,u,a,w,A,p,q,g,r,t,Q,b,N)]
    result=[]
    for i in range(-96,0):result.extend(trace(i*10**8,(i+1)*10**8))
    first=readrow(next(csv.reader(open('line/path0.csv'))))
    for j,S in enumerate(result):
        T=result[j+1][:12] if j+1<len(result) else first
        glue(S[:12],T)
        pins=[]
        for d in rows:
            if S[0]<=round(float(d['spin'])*scale)<S[1]:
                member(S,d)
                pins.append(d['spin'])
        l,u,a,w,A,p,q,g,r,t,Q,b,N=S
        fmt=lambda v:v.str(40,radius=False)
        print(json.dumps(dict(l=l,u=u,settings=[N,0,85],wA=[fmt(y) for z in (w,A,p,q,g) for y in (z.real,z.imag)],rt=[fmt(r),fmt(t)],ratios=[fmt(Q),fmt(b)],pins=pins,glue=True),sort_keys=True))
    member(first,rows[-1])
if __name__=='__main__':main()
