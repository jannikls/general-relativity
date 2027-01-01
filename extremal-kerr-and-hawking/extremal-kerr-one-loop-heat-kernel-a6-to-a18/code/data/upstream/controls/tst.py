if not __debug__: raise SystemExit("Disable optimized Python before verification")
import subprocess,sys,time
from flint import fmpz,fmpq
from fractions import Fraction as F
from math import factorial as f
p=(1<<58)-1
while not(p%4==1 and fmpz(p).is_prime()): p-=2
open('prime','w').write(str(p))
def run(kind,nmax,npt,seed,M,a,b,P=p):
    o=subprocess.run(['./hk',str(kind),str(nmax),str(npt),str(seed),str(P),str(M),str(a),str(b)],capture_output=True,text=True).stdout
    R=[]
    for l in o.splitlines():
        t=l.split(); assert t[0]=='PT',l
        d={'q':(int(t[1]),int(t[2]))}; k=None
        for w in t[3:]:
            if w[0]=='B': k=int(w[1]); d[k]=[]
            else: d[k].append(int(w))
        R.append(d)
    return R
def md(x): x=F(x); return x.numerator%p*pow(x.denominator,-1,p)%p
if __name__=='__main__':
    n=5; N=n+1
    mul=lambda A,B:[sum(A[i]*B[k-i] for i in range(k+1)) for k in range(N)]
    ex=lambda c:[F(c)**k/f(k) for k in range(N)]
    s2=[F(1),F(1,3),F(1,15),F(4,315),F(1,315),F(4,3465)]
    t=time.time(); r=run(1,n,2,5,1,1,1); print('S2xS2 scalar',all(d[0]==[md(x) for x in mul(s2,s2)[1:]] for d in r))
    r=run(2,n,2,7,1,1,7); print('S3 scalar',all(d[0]==[md(x) for x in ex(1)[1:]] for d in r))
    v=[a+b for a,b in zip(mul(ex(2),[a+b for a,b in zip([F(2),F(-4)]+[F(0)]*(N-2),ex(1))]),ex(1))]
    print('S3 vector',all(d[1]==[md(x) for x in v[1:]] for d in r)); sp=[4*x for x in mul(ex(F(3,2)),[F(1),F(-1,2)]+[F(0)]*(N-2))]
    print('S3 spinor',all(d[2]==[md(x) for x in sp[1:]] for d in r)); print(time.time()-t)
    for nm in (3,4,5,6,7):
        t=time.time(); r=run(0,nm,1,3,1,1,7); print(nm,time.time()-t,r[0][0][0],r[0][1][0],r[0][2][0],flush=True)
