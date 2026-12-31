"""Offline cross-checks for the extended characteristic certificate, no remote access."""
import hashlib
from fractions import Fraction as Q
import math
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
from pathlib import Path
import re
import sympy as sp

HERE = Path(__file__).resolve().parent

def require(test):
    if not test:
        raise ArithmeticError("characteristic cross-check failed")

def zero(expr):
    require(sp.cancel(expr) == 0)

def equations():
    r, d, k, q, t, m, f, fp, a, b, h = sp.symbols("r d k q t m F Fp a b h")
    c = m/r
    L = k*(1-c)
    dz = d*k*(c-f*r**2)/r
    mz = t**2/k+f*r**2*L
    qz = d*t/r - d*k*r*fp/2
    ku = -k*q**2/(d*r)
    tu = -L*q/r - d*k*r*fp/2
    ru = a-d
    mu = h-d*f*r**2-(1-c)*q**2/d
    def deriv(x, table):
        return sum(sp.diff(x,p)*p1 for p,p1 in table.items())
    def du(x):
        return deriv(x,{r:ru,m:mu,k:ku,t:tu,f:fp*q/r})
    def dv(x):
        return deriv(x,{r:L,m:mz,d:dz,q:qz,f:fp*(t/r+b)})
    az = du(L)+dz
    bu = dv(q/r)-du(t/r)
    hz = du(mz)+dv(d*f*r**2+(1-c)*q**2/d)
    zero(az-k*(c*a-h)/r)
    zero(bu-t*a/r**2)
    zero(hz-(2*f*r*L*a+f*r**2*az+d*fp*r**2*b))
    kz, duD = sp.symbols('kz duD')
    # Constraints and scalar equation in the reconstructed metric.
    zero(-duD+(duD/d+ku/k)*d+q**2/r)
    zero(dv(L)+(kz/k)*L-(dz/d+kz/k)*L+t**2/r)
    zero(dv(q/r)-((d*t-L*q)/r**2-d*k*fp/2))
    E, U, W, J = sp.symbols('E U W J')
    # Differentiate C_u with respect to z.
    L = sp.Symbol('L')
    A = E*(f*r**2-1)/(4*r)-U*L/r
    mix = -(U*t+L*q)/r**2-E*fp/8
    Uu = 2*W*U-q**2/r
    Au = deriv(A,{E:2*W*E, r:U, U:Uu, f:fp*q/r}) - U*A/r
    zero(Au-2*J*U-2*W*A+L*(q/r)**2+2*q*mix
         -2*U*((E+4*U*L)/(4*r**2)-q*t/r**2-J))
    L = k*(1-c)
    y,v,s,pi,g = sp.symbols('y v s pi g')
    initial = {r:y,d:(s-v)/(2*s),k:1/(2*s*(s-v)),q:y*(pi/s-g)/2,
               t:y*(pi/s+g)/2,m:y*(1+v*v-s*s),h:0}
    zero((mz-mu).subs(initial)-y*y*(pi*pi+s*s*g*g+f-2*v*pi*g))
    zero((L+d).subs(initial)-1)
    zero(((t-q)/r).subs(initial)-g)
    print("Center transport, defect propagation, constraints and initial mass identity OK")

def mesh():
    # Independent description, in units of 1/2048 of the collar width.
    parts = [(8,1),(4,2),(4,4),(12,8),(8,16),(8,32),(16,64),
             (8,32),(8,16),(8,8),(1,64)]
    points=[Q(0)]
    for count,h in parts:
        for _ in range(count):
            points.append(points[-1]+Q(h,2048))
    require(points[-1]==1 and len(points)==86)
    points=points+[z+1 for z in points[1:]]
    return [z/40 for z in points]

def algebra():
    # Reversing the diagonal edge is exact over the rationals.
    for i in range(11):
        h=1
        accum=[]
        for j in range(i+1):
            require(h==math.comb(i,j))
            accum.append((-1)**j*h)
            h=h*(i-j)//(j+1)
        for t in range(11):
            x=Q(t,10)
            require(sum(w*x**j for j,w in enumerate(accum))==(1-x)**i)
    # Grade counts, product lengths, and roundoff allowances in README.md.
    powers=[(i,j,k) for k in range(11) for j in range(11-k) for i in range(11-j-k)]
    require(len(powers)==286 and max(sum(sum(v)==g for v in powers) for g in range(11))==66)
    require(max((i+1)*(j+1)*(k+1) for i,j,k in powers)==80)
    for count,allowance in [(90,'3e-13'),(13,'5e-15'),(50,'7e-15'),(230,'9e-12')]:
        require((1+Q(1,2**53))**count-1 < Q(allowance))
        require((1-Q(1,2**53))**(-count)-1 < Q(allowance))
    require(((1+Q(1,2**53))**13-1)*1024<Q('5e-12'))
    u = Q(1,2**53)
    err = (1+u)**15-1
    require(err/(1-err)<Q('1e-14') and 4*err/(1-err)<Q('7e-15'))
    require(Q(3*8*512,2**22)<Q('0.003'))
    print("Mesh orientation, binomial reflection, degree counts and roundoff bounds OK")

def binary(x):
    return Q.from_float(float(x))

def audit(rows):
    # Recover the exact dyadic parameter intervals from the literals.
    cut = [Q(1,2048),Q(1,1024),Q(1,256),Q(1,256),Q(1,256),Q(1,128)] + [binary('.02')]*7 + [Q(1,16)]
    table = re.findall(r'^\| (0\.\d+) \| (0\.\d+) \| (0\.\d+) \| (\d+) \|$',
                       (HERE.parent/'CENTER.md').read_text(), re.M)
    params = re.findall(r'\{(\.\d+),(\.\d+),([.0-9xp-]+)\}',(HERE/'tube.cpp').read_text())
    require(len(rows)==len(cut)==len(table)==len(params))
    m=mesh()
    last=Q(1,5)
    nc=0
    for line,stop,tab,spec in zip(rows,cut,table,params):
        p=re.fullmatch(r'PASS (\S+) \+/- (\S+) f=(\S+) y=(\S+) j=(\d+) margin>(\S+) cells=(\d+)',line)
        require(p)
        mid,half,f,y=map(binary,p.groups()[:4])
        require([mid,half,f]==list(map(binary,tab[:3])))
        require([mid,half]==list(map(binary,spec[:2])))
        require(stop==binary(float.fromhex(spec[2]) if spec[2].startswith('0x') else spec[2]))
        require(mid-half<last<mid+half)
        last=mid+half
        require(last*(1-stop)<Q(1,4))
        j=int(p[5])
        x=Q(1)
        xs=[]
        while x>stop:
            h=Q(1,16)
            while 16*h>x:
                h/=2
            x=max(x-h,stop)
            xs.append(x)
        require(xs[j]==f and 0<f<Q(1,2))
        idx=[i for i,z in enumerate(m) if binary(z)==y]
        require(len(idx)==1)
        i=idx[0]
        require(m[i]==Q(int(tab[3]),81920))
        nc+=i*(i+1)//2+(i-1)*len(xs)+j+1
        require(nc==int(p[7]) and Q(p[6])>Q(1,10**7))
    require(nc==209939 and last*last*4*(4-Q(1,2**22))>1)

def logs():
    allrows=[]
    for i,host in enumerate(('x86a','x86b'),1):
        content=(HERE/(host+'.log')).read_text().splitlines()
        require(content[0]==f'HOST node-{i}')
        require(content[1]=="bb61da489a7433a2c8fd0b0ce8d1b174215fa39059622f25a7f1e8b4b9e67cca  tube.cpp")
        for row,name in enumerate(("build.sh",),2):
            require(content[row]==hashlib.sha256((HERE/name).read_bytes()).hexdigest()+'  '+name)
        require('START release -O3' in content)
        require('START sanitize -O2 -g -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv -fno-omit-frame-pointer' in content)
        require(content[-1]=='DONE sanitize')
        require(not any(re.search('error|warning|sanitizer|failed',line,re.I) for line in content))
        j=content.index("START release -O3")
        for build in ('release','sanitize'):
            require(content[j].startswith('START '+build))
            for bits in (256,512):
                j+=1
                require(content[j].startswith(f'order=10 prec={bits} segments=85 '))
                data=content[j+1:j+15]
                audit(data)
                allrows.append(data)
                j+=15
                require(content[j]==f'COVER bits={bits} pieces=14 cells=209939 margin>1e-7')
            require(content[j+1]=='DONE '+build)
            j+=2
        require(j==len(content))
    require(all(r==allrows[0] for r in allrows))
    # Tampered cover, coordinate, flux margin and count must be rejected.
    for old,new in (('0.2005','0.201'),('0.00048828125','0.0005'),
                    ('0.04296875','0.04'),('5.62138e-06','0'),('34200','34199')):
        bad=allrows[0].copy()
        bad[0]=bad[0].replace(old,new)
        try:
            audit(bad)
        except ArithmeticError:
            continue
        raise ArithmeticError("mutation survived")
    print("14 overlapping slabs, 209939 cells, 8 matching PDE runs, 5 corruptions rejected")
if __name__=='__main__':
    equations()
    algebra()
    logs()
