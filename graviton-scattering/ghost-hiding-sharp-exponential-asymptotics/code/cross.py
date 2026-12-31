"""Independent high-precision point checks. This file does not use Arb."""
from pathlib import Path
import re,mpmath
from mpmath import mp
if not __debug__: raise RuntimeError('Enable Python assertions')
mp.dps=100
M=mp.mpf
H=mp.pi/2
print('mpmath',mpmath.__version__,'decimal digits',mp.dps)
def load(bits):
    result={}
    for line in Path(str(bits)+'.tsv').read_text().splitlines():
        p=line.split('\t')
        i={'CUT':2,'ROW':3,'LIMIT':1}[p[0]]
        k=(p[0],*map(int,p[1:i]))
        assert k not in result
        result[k]=[tuple(map(M,x.strip('[]').split(' +/- ')+([] if '[' in x else ['0']))) for x in p[i:]]
    return result
A,B=map(load,[256,512])
assert A.keys()==B.keys() and len(A)==21
diffs=[]
for k in A:
    for j,((x,r),(y,s)) in enumerate(zip(A[k],B[k])):
        assert abs(x-y)<=r+s and r>=0 and s>=0
        if (x,r)!=(y,s): diffs.append((k,j))
print('overlap all, changes',diffs)
assert len(diffs)==3
visited=set()
def compare(k,values):
    for tab in [A,B]:
        assert len(values)==len(tab[k])
        for val,(x,r) in zip(values,tab[k]):
            assert abs(val-x)<=r,(k,val,x,r)
    visited.add(k)
const=mp.exp(-1)/mp.pi/8
print('1/(8 pi e)',mp.nstr(const,65))
compare(('LIMIT',),[const])
# Fold all half-waves onto [0,pi]. q=exp(-2t) evolves geometrically.
X,W=mp.gauss_quadrature(56,'legendre')
def cut(c):
    L=c*c
    d=H/c
    h=mp.exp(-2*d)
    S=V=F=M(0)
    for x,w in zip(X,W):
        q=mp.exp(-d*(1+x)); scale=d*w*mp.cos(H*x)/2
        for n in range(int(mp.ceil(88/d))):
            a=scale*4*q*(1-q)/(1+q)**3
            V+=a
            a*=(-1)**n
            S+=a; F+=a*12*q/(L*(1+q)**2+12*q)
            q*=h
    p=mp.sinh(c*mp.pi)/(L*mp.pi)
    price=(1+p*V)/2
    exact=mp.sin(c*mp.asinh(mp.sqrt(3)/c))**2/3
    err=max(abs(p*S-1),abs(1-p*F-exact))
    assert err<M('1e-45'),err
    print('cut',c,'mass/reconstruction max error',mp.nstr(err,4),'W',mp.nstr(price,23))
    compare(('CUT',c),[p*S,1-p*F,price,price*L*mp.exp(-c*mp.pi)])
    return price
# Solve derivative in u=z^(1/4) or sqrt(z) via a polynomial, including the competing minimum.
def floor(L,q):
    if q==4: return M(L+1)**2/(4*L)
    g=M(q)/4; n=4//q
    if q==2 and L==4: return M(1)
    roots=mp.polyroots([g]+[0]*(n-2)+[-L,L*(1+g)],maxsteps=500)
    vals=[(1-1/u)*(1+L/u**n) for u in roots if mp.im(u)==0 and mp.re(u)>=1]
    return max([M(1)]+vals)
def band(q):
    if q==4:return M(1)
    g=M(q)/4
    y=mp.findroot(lambda x: mp.diff(lambda t:mp.sin(t)**(1/g)*t**(1-1/g),x),1)
    return y*mp.sinc(y)**(1/g)
def dual(c,q,h,r):
    L=c*c; g=M(q)/4
    z=[L*mp.sinh(M(h)*(j*10**6-r)/(c*10**12))**2 for j in range(1,12*c+1)]
    assert z[0]>1 and z==sorted(set(z))
    a=[mp.sqrt(1+t/L) for t in z]
    # D(s)=even part of prod(a+x)^2 / prod(a^2-x^2)
    D0=mp.cosh(mp.fsum(2*mp.atanh(1/t) for t in a))
    u=[]
    for j,t in enumerate(a):
        res=L*mp.fprod(v+t for v in a)**2/(2*mp.fprod(v*v-t*t for i,v in enumerate(a) if i!=j))
        u.append(-res/z[j])
    assert abs(D0+mp.fsum(u)-1)<M('1e-60')
    # check away from the three sampled points of the C++ source
    for y in [M(1)/100,M('1.7'),M(10000)]:
        s=L*(1+y*y)
        test=D0+mp.fsum(v*s/(s+t) for v,t in zip(u,z))
        assert abs(test-mp.cos(2*mp.fsum(mp.atan(y/v) for v in a)))<M('1e-60')
    return (1+D0+mp.fsum(min(v,0)*t**(-g) for v,t in zip(u,z)))/2
table={int(line.split('|')[1]):[v.strip() for v in line.split('|')[2:5]] for line in Path('README.md').read_text().splitlines() if re.match(r'^\| [0-9]+ \|',line)}
grid=re.findall(r'\{(\d+),([124]),(\d+),(\d+)\}',Path('bounds.cpp').read_text())
assert len(grid)==15 and len(table)==5
for c,q,h,r in [map(int,t) for t in grid]:
    g=M(q)/4; L=c*c
    f=floor(L,q); lo=dual(c,q,h,r); b=band(q)
    hi=M(1) if f==1 else (cut(c) if q==4 else (1+mp.cosh(H*b*c)**2*H**(2*g-2)/(mp.pi*g*b*b*L))/2)
    key=('ROW',c,q)
    compare(key,[f,lo,hi,b,lo*L*mp.exp(-c*mp.pi)])
    cell=table[c][[1,2,4].index(q)]
    left,right=map(M,cell.strip('[]').split(',')) if cell!='1' else (M(1),M(1))
    for tab in [A,B]:
        assert left<=max(x-rad for x,rad in tab[key][:2])
        assert right>=sum(tab[key][2])
    print('row',c,q,'B,dual,upper,b',*(mp.nstr(x,13) for x in (f,lo,hi,b)),'outward',cell)
assert visited==A.keys()
print('all fields',sum(map(len,A.values())),'checked at both precisions')
