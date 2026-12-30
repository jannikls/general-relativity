"""One real zonal component. No projected power-sum/Fischer matrix code.

Packed exponents (radix 64) of S,U,D,q1,q2,q3.  q_i=(M^i)[0,0].
All Gaussians are standard normals.  Exact verification on the SSH workers.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm,prod,factorial,comb
from itertools import combinations_with_replacement,product
from pathlib import Path
import re,hashlib
memo=lru_cache(None)
units=[64**i for i in range(6)]
weights=[1,2,3,1,2,3]
def plus(out,a,b=1,shift=0):
    for k,c in a.items():
        key=k+shift
        out[key]=out.get(key,0)+b*c
        if not out[key]:del out[key]
    return out
class P(dict):
    def __add__(a,b):return plus(P(a),b)
    def __sub__(a,b):return plus(P(a),b,-1)
    def __mul__(a,b):
        if isinstance(b,int):return plus(P(),a,b)
        r=P()
        for k,c in a.items():plus(r,b,c,k)
        return r
    __rmul__=__mul__
one=P({0:1})
S,U,D,A,B,C=[P({k:1}) for k in units]
ps=[None,S,S*S-2*U,S*S*S-3*S*U+3*D]
qs=[one,A,B,C]
for t in [ps,qs]:
    for j in range(4,7):t.append(S*t[-1]-U*t[-2]+D*t[-3])
@memo
def terms(k):
    return [(i,(k//u)%64) for i,u in enumerate(units) if k//u%64]
def weight(k):return sum(e*weights[i] for i,e in terms(k))
def evaluate(p,x):return sum(c*prod(x[i]**e for i,e in terms(k)) for k,c in p.items())

def calculus(n):
    # The unprojected axis retains all the trace terms even for q_1.
    lap=[6*n*one,4*(n-1)*S,2*(n-2)*U,6*one,(2*n+16)*A+2*S,
         (4*n+30)*B+6*S*A+2*ps[2]]
    metric={(0,0):4*S,(0,1):8*U,(0,2):12*D,(1,1):4*S*U+12*D,
            (1,2):8*S*D,(2,2):4*U*D}
    for l in range(1,4):
        metric[0,l+2]=4*l*qs[l]
        metric[1,l+2]=4*l*(S*qs[l]-qs[l+1])
        metric[2,l+2]=4*l*D*qs[l-1] if l>1 else 4*(C-S*B+U*A)
        for j in range(l,4):
            metric[l+2,j+2]=sum((4*qs[l-i+k]*qs[j-1-k+i]
                                 for i in range(l) for k in range(j)),P())
    @memo
    def delta(k):
        out=P()
        for i,e in terms(k):
            plus(out,lap[i],e,k-units[i])
            for j,f in terms(k):
                if i<=j:plus(out,metric[i,j],e*(e-1 if i==j else 2*f),k-units[i]-units[j])
        return out
    @memo
    def avg(k):
        if not k:return 1
        val=sum(c*avg(t) for t,c in delta(k).items())
        m,r=divmod(val,2*weight(k))
        assert not r
        return m
    def dot(p,q):return sum(a*b*avg(k+l) for k,a in p.items() for l,b in q.items())
    def apply(p,w,offset):
        # Integral scale and polynomial for the full shifted Hamiltonian.
        coeff=[w,3*n*w/2-offset,-w/4,1/(8*(n-1)*w*w)]
        den=lcm(*(x.denominator for x in coeff))
        e,h,s,u=[int(x*den) for x in coeff]
        r=P()
        for k,a in p.items():
            plus(r,delta(k),-e*a)
            plus(r,one,(h+2*weight(k)*e)*a,k)
        plus(r,p,s,1)
        plus(r,p,u,64)
        return r,den
    return dot,apply,delta,metric

def basis(n,r,bound):
    marks={():one}
    if r:
        marks={}
        for tag in combinations_with_replacement(range(1,min(4,n)),r//2):
            a=tag[0]
            m=n*qs[a]-ps[a]
            if r==4:
                b=tag[1]
                m=((n+4)*(n+2)*qs[a]*qs[b]-(n+2)*(ps[a]*qs[b]+ps[b]*qs[a]+4*qs[a+b])
                   +ps[a]*ps[b]+2*ps[a+b])
            marks[tag]=m
    out=[]
    for h in range(bound+1):
        for tag,p in marks.items():
            for k in range(1 if n==2 else 1+h//3):
                for j in range(1+h//2):
                    i=h-sum(tag)-3*k-2*j
                    if i>=0:out.append(plus(P(),p,1,i+64*j+4096*k))
    return out

def signs(matrix):
    # Rational elimination with unit lower triangular operations.
    a=[list(map(F,row)) for row in matrix]
    pivots=[]
    while a:
        p=a[0][0]
        if not p:return []
        pivots.append(1 if p>0 else -1)
        a=[[t-r[0]*b/p for t,b in zip(r[1:],a[0][1:])] for r in a[1:]]
    return pivots
def emit(m,positive,fp):
    assert [list(t) for t in zip(*m)]==m
    assert signs(m)==[1]*positive+[-1]*(len(m)-positive)
    # Pass uneliminated data to a separate interval determinant test.
    den=lcm(*(v.denominator for row in m for v in row))
    print(len(m),positive,*[int(den*v) for row in m for v in row],file=fp)
def finite(row,vectors,fp):
    n,width,x,g,d,q,s,t,u,a,b=row
    dot,act,_,_=calculus(n)
    w=F(width,100)
    L=F(9*n,8)+F(x,1000)
    counts=[]
    def testsign(y):emit([[y]],0,fp)
    for rep,order in [(0,s),(2,t),(4,u)]:
        if not order:continue
        low=basis(n,rep,q)
        trial=basis(n,rep,order)
        k=len(low)
        count=k-int(rep==0)
        counts.append(count)
        def read():
            coords=list(map(int,next(vectors).split()))
            assert len(coords)==len(trial)
            p=P()
            for v,c in zip(trial,coords):
                if c:plus(p,v,c)
            y,den=act(p,w,L)
            return p,y,den
        tests=[read() for j in range(count)]
        G=[[dot(v,z) for z in low] for v in low]
        T=[[dot(v,y) for _,y,_ in tests] for v in low]
        H=[[dot(y,z)-F(d*den,1000)*dot(v,z) for _,z,_ in tests] for v,y,den in tests]
        def join(H):return [r+t for r,t in zip(G,T)]+[list(t)+r for r,t in zip(H,zip(*T))]
        M=join(H)
        emit(M,k,fp)
        if n==3 and rep==0:
            dup=[r[:-1]+r[-2:-1] for r in M[:-1]+M[-2:-1]]
            assert not signs(dup)
            assert signs(H)!=[-1]*count # dropping the projected subtraction
            weak=[[dot(y,z)-F(den,1000)*dot(v,z) for _,z,_ in tests] for v,y,den in tests]
            assert signs(join(weak))!=signs(M)
        if rep==0:
            v,y,c=read()
            testsign(dot(v,y)+F(c*(x+g),1000)*dot(v,v))
            if a:
                v,y,c=read()
                testsign(dot(y,y)+F(c*(10*x+a),10000)*dot(v,y))
        if rep==2 and b:
            v,y,c=read()
            testsign(dot(v,y)+F(c*(10*x-b),10000)*dot(v,v))
    assert counts==([3,2,1] if n==2 else [3,3,1] if n<=6 else [3,3] if n<=21 else [1,1])
    print('forms',n,*counts,1,a,b,flush=True)

def polynomial(coeff,z):return sum(F(c)*z**i for i,c in enumerate(coeff))
def tail():
    # Compare literally to the TeX table through order six.
    tex=Path('paper.tex').read_text()
    table=re.findall(r'^\$(\d+)m_(\d)\$&\$([0-9,-]+)\$',tex,re.M)
    assert len(table)==10
    for tensor in [0,1]:
        mom=[[F(1)],[F(0)]]
        for den,j,nums in table[tensor*5:tensor*5+5]:
            assert int(j)==len(mom)
            mom.append([F(int(c),int(den)) for c in nums.split(',')])
            assert len(mom[-1])<=int(j)+1
        # Coefficient identities after clearing d^k. Degree <= 2k+4 in n.
        for n in list(range(3,22))+[60,61,62,1000]:
            dot,act,_,_=calculus(n)
            z=F(1,n-1)
            p=n*A-S if tensor else S-3*n*one
            mu=2-z/2 if tensor else F(5,2)
            v=[(p,1)]
            for j in range(3):
                f,c=act(v[-1][0],F(1),F(9*n,8)+mu)
                v.append((f,c*v[-1][1]))
            for i,(f,c) in enumerate(v):
                for j,(g,b) in enumerate(v):
                    assert F(dot(f,g),c*b*dot(p,p))==polynomial(mom[i+j],z)
            if not tensor:
                f,c=act(one,F(1),F(9*n,8))
                g,b=act(f,F(1),F(9*n,8))
                assert dot(one,f)==0 and F(dot(f,f),c*c)==9*(1+z)/32
                assert F(dot(f,g),b*dot(f,f))==F(25,6)+2*z
        u,v=(F(290,1000),F(21,1000)) if tensor else (F(242,1000),F(15,1000))
        def margin(z,project=True):
            m=[polynomial(f,z) for f in mom]
            x=(2-z/2 if tensor else F(5,2))-F(1034,1000)
            a=[1,-u,v];b=[x,1-x*u,x*v-u,v]
            def product(a,b):return sum(c*d*m[i+j] for i,c in enumerate(a) for j,d in enumerate(b))
            return F(15,1000)*product(a,b)-product(b,b)+project*product([1],b)**2
        # Bernstein coefficients on [0,1/60], degree <= 6 (each b_i has
        # degree <= 3-i, each a_i <= 2-i, m_j has degree <= j).
        values=[margin(F(i,360)) for i in range(7)]
        a=[F(0)]*7
        basis=[F(1)]
        for i in range(7):
            for j,c in enumerate(basis):a[j]+=c*values[0]/factorial(i)
            values=[b-c for b,c in zip(values[1:],values)]
            basis=[6*c-i*d for c,d in zip([0]+basis,basis+[0])]
        Bc=[sum(a[j]*F(comb(i,j),comb(6,j)) for j in range(i+1)) for i in range(7)]
        assert min(Bc)>F(8,1000) and margin(F(1,60),False)<0
        nums=[c*60**i*512000000000000 for i,c in enumerate(a)]
        assert all(t.denominator==1 for t in nums)
        print('tail',tensor,'Bernstein minimum',min(Bc),'coefficients',*nums)
    # all z>=0 by positive coefficients, negative control on the constant
    assert F(9,32)>F(33,500)*(F(25,6)+F(33,500)) and F(9,32)>F(66,500)
    assert F(9,32)<F(67,1000)*(F(25,6)+F(67,1000))

if __name__=='__main__':
    tail()
    with open('matrices','w') as fp,open('witnesses') as vectors:
        for i,line in enumerate(Path('trials').read_text().splitlines()[206:],2):
            row=list(map(int,line.split()))
            assert i==row[0]
            finite(row,vectors,fp)
        assert i==60 and vectors.read()==''
    m=Path('matrices').read_bytes()
    print('matrices',len(m.splitlines()),hashlib.sha256(m).hexdigest())
