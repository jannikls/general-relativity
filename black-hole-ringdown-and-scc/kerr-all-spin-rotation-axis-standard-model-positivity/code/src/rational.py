"""Standard library check of raw gain assembly with a single finite-X correction."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from fractions import Fraction as F
from pathlib import Path
import math,bisect,sys
def atan(n,m):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(m))
pi=16*atan(5,41)-4*atan(239,40)
assert pi<F(22,7)
# Taylor polynomial has only positive terms.
exp35=sum(F(35**i,math.factorial(i)) for i in range(90))
assert exp35>10**15
def sqrt_down(z):
    return F(math.isqrt(int(z*10**80)),10**40)
def get(p):return p.read_text().splitlines()
def run(d):
    def read(n):return get(d/(n+'.txt'))
    t=[tuple(map(F,l.split()[:5])) for l in read('ang0')+read('angx0')]
    cuts=[r[0] for r in t]
    assert len(t)==747 and t[0][0]==F(1,5) and t[-1][1]==40
    assert all(r[1]==s[0] for r,s in zip(t,t[1:]))
    jobs=read('jobs');g=read('gain');credits=read('credit')
    assert len(jobs)==len(g)==10010 and len(credits)==65
    n=fail=used=0;least=100
    widths=[F(1,100)]*118+[F(2,100)]*36
    for i,rec in enumerate(credits):
        a,b=F(i,200),min(F(i+1,200),F(12,37))
        prefix=sqrt_down((1+a*a)**3/(1-a*a))/(2*pi*pi)
        s=F(0);count=0;x=F(8,25)
        for width in widths:
            y=x+width
            h=list(map(int,jobs[n].split()))
            assert [F(*h[j:j+2]) for j in range(0,8,2)]==[a,b,x,y]
            assert F(314,100)*(4*x/b**2-2*b/F(35,37))>35
            assert max(2*b,2*y/(1+F(35,37)))/F(35,37)<3
            lo=x/b;hi=y/a if a else 40
            k=bisect.bisect_right(cuts,lo)-1
            r=t[k:bisect.bisect_right(cuts,hi)] if lo<40 else []
            if hi>=40:r.append((0,0,F(49907,10000),F(50512,10000),F(9603,10000)))
            assert h[8:]==[int(min(z[2] for z in r)*10000)-1,int(max(z[3] for z in r)*10000)+2]
            scale=int(min(z[4] for z in r)*10**9)-1
            v=g[n].split()
            if v[0]=='fail':fail+=1
            else:
                D=F(math.nextafter(float(v[0]),-math.inf))
                U=D-2*(D+2)/exp35
                if U>0:
                    count+=1
                    s+=x*width*U*scale
            x=y;n+=1
        assert x==F(111,50)
        j,l,h,c,r,q=map(F,rec.split())
        assert (i,a,b,count)==(j,l,h,c)
        paid=s*prefix
        assert paid>=min(r,q),(d,i,float(paid),r,q)
        least=min(least,paid-min(r,q));used+=count
    print(str(d),'used',used,'failed boxes',fail,'other uncredited',n-used-fail,
          'min remaining fraction of one nanounit',int(least*10**9)/10**9)
if len(sys.argv)<2: raise SystemExit("Supply at least one result directory")
for d in sys.argv[1:]:run(Path(d))
print('RATIONAL_OK',len(sys.argv)-1)
