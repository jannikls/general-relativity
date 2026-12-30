"""Offline exact checks for SMALLQ.md. Does not perform the Arb sweep."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from math import comb
import re

BASE=Path(__file__).resolve().parent
DATA=BASE/'data'
LIMIT={90:('1.02e-7','5.5e-9'),95:('4.1e-9','2.9e-10'),99:('4.3e-11','2.5e-12')}

def check(test,label):
    if not test:raise ArithmeticError('smallq '+label)

# Polynomials indexed by the exponents of r and d.
class Poly(dict):
    def __init__(self,x=0):super().__init__(x if isinstance(x,dict) else {(0,0):x})
    def __add__(self,x):
        y=Poly(self)
        for k,v in Poly(x).items():y[k]=y.get(k,0)+v
        return y
    __radd__=__add__
    def __mul__(self,x):
        y=Poly()
        for (i,j),v in self.items():
            for (p,q),w in Poly(x).items():y[i+p,j+q]=y.get((i+p,j+q),0)+v*w
        return y
    __rmul__=__mul__
    def __sub__(self,x):return self+(-1)*x
    def __rsub__(self,x):return x+(-1)*self
    def __pow__(self,p):return self*(self**(p-1)) if p>0 else Poly(1)
    def diff(self):return Poly({(i-1,j):i*v for (i,j),v in self.items() if i})

def analytic():
    r=Poly({(1,0):1});d=Poly({(0,1):1});a2=1-d*d;D=r*r+a2;delta=D-2*r
    L=delta*(2*r*(r*r-a2)+a2*delta)
    # Starting with H0 = num/D^2, differentiate twice by the quotient rule.
    num=L.diff()*D-8*r*L
    for p in (2,3):num=num.diff()*D-p*D.diff()*num
    U=12*D**4-num
    shifted=sum(c*(r+1+d)**i*(d**j) for (i,j),c in U.items() if c)
    for i in {i for i,j in shifted}:
        row=[(j,c) for (k,j),c in shifted.items() if i==k and c]
        if not row:continue
        least=min(j for j,c in row)
        check(sum(c*Q(1,2)**(j-least) if c<0 else c*(j==least) for j,c in row)>=0,'geometric term')
    n=Q(13,2);d0=Q('.14');d1=Q('.436');t=Q('.18');pi=Q('3.14');e=1-1/(4*n*n)
    check(d0*d0<1-Q('.99')**2 and 1-Q('.90')**2<d1*d1,'spin')
    check(d0*e>(1+2*d1)**2*t*t,'initial derivative')
    check((12*d1/(n*pi))**2/(8*(1-d1))<Q('.015'),'negative m')
    check(12*d0*e>24*Q('.015')+12/n**2,'concavity')
    check(4*pi*n*t>12 and 2*(1+t*t+1/n**2)<3,'thermal and angular')
    check(sum(Q(comb(2,i),40**i)*Q(1,12**j)*[1,1,2,6][i+j]/2**(i+j+1) for i in range(3) for j in range(2))<Q('.535'),'outer integral')

def parse(txt,prec):
    lines=iter(txt.splitlines());check(prec in (384,512),"precision")
    data=[]
    def row(prefix,has_count):
        line=next(lines)
        fields=line.split(' [');key=fields[0].split()
        check(key[:len(prefix.split())]==prefix.split(),'ordering')
        check(len(fields)==3 and len(key)==len(prefix.split())+has_count,'number of cells')
        count=int(key[-1]) if has_count else 0
        if has_count:check(count>0,'count')
        balls=[]
        for field in fields[1:]:
            m=re.fullmatch(r'([.0-9e+-]+) \+/- ([.0-9e+-]+)\]',field)
            check(m,'ball');x,e=map(Q,m.groups());check(0<e<x,'loss sign');balls.append((x-e,x+e))
        data.append((key,balls));return count,balls
    for spin in (90,95,99):
        total=0;parts=[]
        for ell in range(6,22):
            count,loss=row(f'low {spin} {ell}',1);parts.append(loss);total+=count
        count,tail=row(f'tail {spin}',1);check(count==864,'mesh');parts.append([tail[1],tail[1]])
        _,outer=row(f'outer {spin}',0);parts.append(outer)
        count,budget=row(f'total {spin}',1);check(count==total,'box reduction')
        for i in (0,1):
            lo,hi=budget[i];check(sum(b[i][0] for b in parts)<=hi and sum(b[i][1] for b in parts)>=lo,'ball reduction')
            check(max(hi,sum(b[i][1] for b in parts))<Q(LIMIT[spin][i]),'charge')
    check(next(lines,None) is None,'trailing output');return data

def tabulated(p):
    rows=(DATA/f'outer-{p}.tsv').read_text().splitlines()
    check(rows[0].split()==['kind','spin_percent','ell','cells','first_mid','first_rad','second_mid','second_rad'],'columns')
    for row in rows[1:]:
        kind,s,l,c,a,b,x,y=row.split('\t')
        check(bool(l)==(kind=='low') and bool(c)==(kind!='outer'),'table field')
        key=' '.join(k for k in (kind,s,l,c) if k)
        yield f'{key} [{a} +/- {b}] [{x} +/- {y}]'

def verify():
    analytic()
    x,y=[parse('\n'.join(tabulated(p)),p) for p in (384,512)]
    for (key,a),(other,b) in zip(x,y,strict=True):
        check(key==other and all(l<=v and u<=h for (l,h),(u,v) in zip(a,b)),'paired bounds')
    print("PASS exterior barriers and outer loss")
