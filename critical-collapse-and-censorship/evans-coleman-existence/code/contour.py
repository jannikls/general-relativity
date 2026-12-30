"""Pure integer interval replay of the small contours and the 6077 interpolation."""
from proof.dyadic import B,S
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json
assert __debug__
def atan_inv(n):
    v=sum((Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(96)),Q(0))
    return B(v,Q(1,193*n**193))
pi=16*atan_inv(5)-4*atan_inv(239)

def complex_mul(z,w):
    a,b=z
    c,d=w
    return (a*c-b*d,a*d+b*c)
def add(z,w):return z[0]+w[0],z[1]+w[1]
def modulus(z):
    x,y=map(abs,z)
    return (x*x+y*y).sqrt()
def real(s):
    v=s.strip().strip('[]').split('+/-')
    return B(v[0].strip() or '0',B(v[1].strip()) if len(v)>1 else 0)
def parse(lines):
    return [tuple(map(real,s.split(';'))) for s in lines]
def dft(x):
    n=len(x)
    assert n>=4
    a=-2*pi/n
    # |a| < 2, Taylor remainder by bounded real derivatives.
    def trig(start):
        v=sum((-1)**j*a**(2*j+start)/factorial(2*j+start) for j in range(60))
        return B(v,B(Q(2**120,factorial(120))))
    z=trig(0),trig(1)
    w=[(B(1),B(0)),z]
    for k in range(2,n):w.append(complex_mul(w[k//2],w[(k+1)//2]))
    def split(y):
        m=len(y)
        if m==1:return y
        p=next(j for j in range(2,m+1) if m%j==0)
        children=[split(y[j::p]) for j in range(p)]
        ans=[]
        for k in range(m):
            t=children[0][k%(m//p)]
            for j in range(1,p):
                t=add(t,complex_mul(w[(k*j%m)*(n//m)],children[j][k%(m//p)]))
            ans.append(t)
        return ans
    return [(u/n,v/n) for u,v in split(x)]
def ring(data,name):
    header,m,*body=data.splitlines()
    tags={'mono':'mono 4 1e-18 1e-34 0.001','quad':'quad 64 .030 .030 2',
          'dip':'dip 10 .0001 .0001 .12','odd':'odd 18 .0003 .0003 .24'}
    assert tags[name]==header
    _,n,r,h,R=header.split()
    n=int(n)
    assert n==len(body)
    t=B(Q(r)/Q(R))
    v=B(Q(h)/Q(r))
    M=real(m)
    assert M>0
    a=dft(parse(body))
    size=[modulus(z)*v**j for j,z in enumerate(a)]
    # Multiply the geometric factor before powers to preserve small errors.
    alias=(2*M/(1-t))
    for j in range(n):alias=alias*t
    gap=size[1]-size[0]-sum(size[2:])-alias
    assert gap>B(dict(mono='4e-33',dip='5e-6',quad='25',odd='7e-8')[name])
    if name=='mono':
        # T(z)=z-F(c+h*z)/(a1*h/r). Bound its defect and derivative
        # on the closed unit disk by estimating the alias on the double disk.
        assert (size[0]+alias)*10<size[1]
        assert (sum(j*size[j] for j in range(2,n))+alias)*10<size[1]
    return gap
def tile(folder):
    g=json.loads((folder/'grids.json').read_text())
    assert (g['index'],g['ell'],g['order'],g['m'],g['target'],len(g['configs']))==(77,0,312,2560,200,175)
    assert g['top']<2100
    a=json.loads((folder/'geometry.json').read_text())
    assert [a[k] for k in ['ell','Im_min','Im_max','center_im','sampling_radius','outer_radius']]==['0','652.380','671.860','662.1200','10.7300','21.460']
    assert Q('4.501')**2+Q('9.740')**2<Q('10.73')**2
    pts=parse((folder/'points').read_text().splitlines())
    assert len(pts)==g['m']
    assert all(sum((u.h-u.l) for u in z)*10**8<4*S for z in pts)
    a=dft(pts)
    err=B(Q(4,2**(g['m']-g['top'])))
    gap=modulus(a[0])-sum(map(modulus,a[1:]))-err
    assert gap>17000
    return gap
def rectangle(data,wide=False):
    """Integer Bernstein hulls, with a ray count. No argument function or evaluation grid."""
    pts=parse(data.splitlines())
    assert len(pts)==209
    a=dft(pts+[(x,-y) for x,y in pts[-2:0:-1]])
    assert all(v.l<=0<=v.h for u,v in a)
    coeff=[(u.l+u.h)//2 for u,v in a[:101]]
    e=4*B(10**104)/2**416+sum(abs(x-B.raw(k,k)).upper() for (x,y),k in zip(a,coeff))
    e+=sum(map(modulus,a[101:]))
    assert e<B('1e-6')
    # The images of polygon vertices are exact rational pairs, with a
    # positive common denominator per edge. A coordinate gap of 1e-6
    # separates the entire Bernstein hull (hence also its chord) from 0.
    def subdivide(c,d,depth):
        assert depth<22
        for axis in (0,1):
            lo=min(z[axis] for z in c)
            hi=max(z[axis] for z in c)
            if lo*10**6>d or hi*10**6 < -d:
                (x,y),(u,v)=c[0],c[-1]
                return int(y<=0<v and x*v-u*y>0)-int(v<=0<y and x*v-u*y<0),1
        left=[];right=[]
        n=len(c)-1
        for i in range(n,-1,-1):
            left.append((c[0][0]<<i,c[0][1]<<i))
            right.append((c[-1][0]<<i,c[-1][1]<<i))
            c=[(x+u,y+v) for (x,y),(u,v) in zip(c,c[1:])]
        a,u=subdivide(left,d<<n,depth+1)
        b,v=subdivide(right[::-1],d<<n,depth+1)
        return a+b,u+v
    def edge(p,q):
        c=[(coeff[-1],0)]
        d=S
        for n,k in enumerate(reversed(coeff[:-1]),1):
            d*=8000*n
            a=[complex_mul(p,z) for z in c]+[(0,0)]
            b=[(0,0)]+[complex_mul(q,z) for z in c]
            c=[((n-i)*x+i*u+k*(d//S),(n-i)*y+i*v)
                for i,((x,y),(u,v)) in enumerate(zip(a,b))]
        return subdivide(c,d,0)
    corners=[(-1,-6000),(5000,-6000),(5000,6000),(-1,6000),(-1,-6000)]
    if wide:corners=[(-1,-7800),(1050,-7800),(1050,7800),(-1,7800),(-1,-7800)]
    assert all(x*x+y*y<8000**2 for x,y in corners)
    count,leaves=map(sum,zip(*(edge(x,y) for x,y in zip(corners,corners[1:]))))
    assert count==(1 if wide else 2)
    return count,leaves
