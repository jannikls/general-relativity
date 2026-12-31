"""Split-free interval summation. No project imports. Includes analytic charge."""
from flint import arb as A,ctx,fmpz_poly
from pathlib import Path
from functools import lru_cache
import sys,re
def ensure(ok,*args):
    if not ok: raise ArithmeticError(args)
def moment(n,a,b):
    # integral from b to infinity, incomplete gamma via a factorial series
    term=total=A(1)
    for i in range(1,n+1):
        term=term*a*b/i
        total+=term
    from math import factorial
    return total*factorial(n)*(-a*b).exp()/a**(n+1)
def charge(ext):
    P,scale,bound,cut,k0,U,rho,logs,orders=(
        (420,256,360,49,52,50,A(3)/2,(50,210,100,310),(420,920,640,1120)) if ext else
        (248,160,235,36,40,38,A(33)/20,(32,139,63,207),(248,508,344,632)))
    pi2=A.pi()**2
    ensure(bound**2>U**3 and (k0-1)**2*cut<=bound**2<=k0**2*cut,"domains")
    # use 2*k0+10 as an upper count at small k.
    freq=((2*k0+10)*moment(2,A(23)/10,cut)+2*moment(3,A(51)/20,k0))/pi2
    sep=moment(5,A(193)/100,U)/(pi2*(k0-1)**3)
    const=4*8000*A(bound)**4/pi2/(rho-1)
    interp,high,left,right=[const*A(log).exp()*rho**(1-order) for log,order in zip(logs,orders)]
    low=(2*scale+10)*A(cut)**2/bound**4*(left+right)
    tail=2*(interp+2*P*high)/(3*(scale-1)**3)
    print("truncation",freq.str(10),sep.str(10),"quadrature",low.str(10),tail.str(10))
    return freq+sep+low+tail
@lru_cache(None)
def weights(P,start,odd,bits):
    # Form each shifted Chebyshev polynomial over ZZ, then apply the
    # Hurwitz moment functional before evaluating its nodal representer.
    ctx.prec=bits+3*P+80
    a=A(start+odd)/2
    moments=[A(4+2*i).zeta(a)*((start//2)**(2*i))/16 for i in range(P)]
    prev=fmpz_poly([1]); x=fmpz_poly([-1,2]); cur=x
    values=[moments[0]]
    for n in range(1,P):
        values.append(sum((c*m for c,m in zip(cur.coeffs(),moments)),A(0)))
        prev,cur=cur,2*x*cur-prev
    ctx.prec=bits
    cs=[(A(i)/(2*P)).cos_pi() for i in range(4*P)]
    nodal=[(values[0]+2*sum((values[n]*cs[(n*(2*i+1))%(4*P)] for n in range(1,P)),A(0)))/P for i in range(P)]
    ensure(sum(nodal).overlaps(moments[0]),'mass')
    print("moment k >=",start+odd,moments[0].str(30),"L1",sum(map(abs,nodal)).str(15))
    return nodal
def load(text):
    levels={};nodes={};summed={}
    for line in text.splitlines():
        if line.startswith(('L ','level ','sample ','J ')):
            typ,j,k,v=line.split(maxsplit=3);j,k=int(j),int(k)
            if typ=='level':
                m,v=v.split(maxsplit=1)
                ensure(int(m)==1+int(j!=0 and k>j),'multiplicity')
            d=levels if typ in ('L','level') else nodes
            ensure((j,k) not in d,'duplicate')
            d[j,k]=A(v)
        elif line.startswith('aggregate '):
            summed[int(line.split()[1])]=A(line.split(' sum ')[1].split(' expanded ')[0])
    return levels,nodes,summed
def calc(text,bits,ext,host):
    ctx.prec=bits
    P,split=(420,256) if ext else (248,160)
    levels,nodes,summed=load(text)
    spins=(1,2,4) if ext else (0,1,2,4)
    print(host,bits,ext,len(levels),len(nodes))
    ensure(set(levels)=={(j,k) for j in spins for k in range(1-j,split,2)},'ladders')
    ensure(set(nodes)=={(j,k) for j in spins for k in range(P)},'samples')
    extra=charge(ext)
    ensure(extra<A('1e-38' if ext else '3e-30'),'budget',extra)
    results={}
    for j in spins:
        low=sum(levels[j,k]*(1+int(j>0 and k>j)) for k in range(1-j,split,2))
        w=weights(P,split,(1-j)%2,bits)
        high=sum(nodes[j,k]*v for k,v in enumerate(w))*(2 if j else 1)
        raw=low+high
        if summed:ensure(raw.overlaps(summed[j]),'high functional',j,raw,summed[j])
        results[j]=raw+A(0,extra)
        print(j,'tail',high.str(36),'raw',raw.str(48),'total',results[j].str(42))
    g,p,f=[results[j] for j in (4,2,1)]
    ensure(f<0,'Weyl')
    ratio=-(g+p)/f
    print('critical',ratio.str(50))
    if ext or bits==512 or summed:
        ensure(A('575.6747143809607358519619')<ratio<A('575.6747143809607358519620'),ratio)
    if ext:ensure(abs(ratio-A('575.674714380960735851961983758602625'))<A('3e-34'),'resolution')
    for n in (575,576):
        z=g+p+n*f+A(0,A('3.641e-11')*(2+n))
        print('matched',n,z.str(15))
        ensure(z>0 if n==575 else z<0,'sign')
    return results,levels,nodes
ctx.threads=1
print('working precision for moments = requested bits + 3P + 80')
for bits in (256,512):
    for host in ('arm','linuxA','linuxB'):
        base=calc(Path(f'logs/{host}/{bits}.sum').read_text(),bits,False,host)
for file in sys.argv[1:]:
    parts=re.split(r'^FLINT \S+ precision (\d+) profile (\d+)\n',Path(file).read_text(),flags=re.M)
    ensure(len(parts)>1,'absent record')
    for i in range(1,len(parts),3):
        b,ex,data=parts[i:i+3]
        other=calc(data,int(b),bool(int(ex)),file)
        for k in range(1 if int(ex) else 3):
            ensure(all(v.overlaps(base[k][key]) for key,v in other[k].items()),'cross test',file,k)
        print('overlap through',('coefficients' if int(ex) else 'all levels and all samples'))
print('PASS independent summation')
