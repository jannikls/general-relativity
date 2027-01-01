"""Independent static tensor, including the two rims. No imports from the package."""
import sys, re, flint
from flint import arb as A, acb as C, ctx
from math import comb, factorial
from pathlib import Path
from functools import lru_cache
ctx.threads=1
ctx.prec=bits=int(sys.argv[1])
print('INDEPENDENT','verification',sys.version.split()[0],flint.__version__,flint.__FLINT_VERSION__,bits,ctx.threads)
pi=A.pi()
ii=C(0,1)
def need(p,*info):
    if not p: raise ValueError(info)
def thermal(a,m):
    b=(1-a*a).sqrt()
    if not m or a==0:return b
    if a==1:return pi*m
    return pi*m*a/(pi*m*a/b).tanh()
def kernel(a,l,m):
    k=thermal(a,m)
    for j in range(1,l+1):
        k*=1+(m*m-j*j)*a*a/(j*j)
    return k
# Build the six quadrupole weights independently, by discrete rotations of E.
def weights(n,e):
    c=sum(i*j for i,j in zip(n,e))
    def H(i,j):
        return ((105*c*c-15)*n[i]*n[j]+(3-15*c*c)*int(i==j)
                 -30*c*(n[i]*e[j]+n[j]*e[i])+6*e[i]*e[j])/2
    T=[[H(i,j) for j in range(3)] for i in range(3)]
    def dot(u,v):return sum(u[i][j]*v[i][j] for i in range(3) for j in range(3))
    def corr(t):
        R=[[t.cos(),-t.sin(),0],[t.sin(),t.cos(),0],[0,0,1]]
        return sum(T[i][j]*T[k][l]*R[i][k]*R[j][l] for i in range(3) for j in range(3)
                   for k in range(3) for l in range(3))/dot(T,T)
    cp=corr(pi)
    ch=corr(pi/2)
    return [(1+cp+2*ch)/4,(1-cp)/2,(1+cp-2*ch)/4]
X,Y,Z=[[A(int(i==j)) for j in range(3)] for i in range(3)]
W=[weights(n,e) for n,e in [(Z,Z),(Z,X),(X,X),(X,Y),(X,Z),((A(3)/5,0,A(4)/5),(0,A(5)/13,A(12)/13))]]
# Even hypergeometric argument. Include dR/d(rho), evaluated via contiguous functions.
def exterior(l,m,a,r):
    p=l+1
    rho=A(r-1)
    b2=1-a*a
    D=rho*rho-b2
    z=b2/(rho*rho)
    h=A(p)+A(1)/2
    if a==1:
        u=-(a*m/rho)**2/4
        y=u.hypgeom_0f1(h)
        dy=u.hypgeom_0f1(h+1)/h
        return y/rho**p,D*(-p*y-2*u*dy)/rho**(p+1)
    mu=ii*m*a/b2.sqrt()
    A1=(p+mu)/2
    A2=A1+A(1)/2
    y=C(z).hypgeom_2f1(A1,A2,h)
    yz=C(z).hypgeom_2f1(A1+1,A2+1,h+1)*A1*A2/h
    scale=((1-z).log()*mu/2).exp()/rho**p
    val=scale*y
    flux=D*scale*((-p+mu*z/(1-z))*y-2*z*yz)/rho
    need(val.imag.contains(0) and flux.imag.contains(0) and val.is_finite() and flux.is_finite(),l,m,'radial')
    return val.real,flux.real
# Derivatives by explicit polynomial, no recurrence, including pole by limit.
@lru_cache(None)
def spherical(l,m,pt):
    x=A(pt)/5
    u=(1-x*x).sqrt()
    def power(v,n):return v**n if n else A(1)
    P=[]
    for d in range(3):
        q=m+d
        P.append(sum((A((-1)**k*comb(l,k)*comb(2*l-2*k,l)*factorial(l-2*k))
                     /factorial(l-2*k-q)*power(x,l-2*k-q) for k in range((l-q)//2+1)),A(0))/2**l)
    g=power(u,m)
    gp=m*x*power(u,m-1) if m else A(0)
    gpp=-m*g+(m*(m-1)*x*x*power(u,m-2) if m>1 else A(0))
    N=(A((2*l+1)*factorial(l-m))/(4*pi*factorial(l+m))).sqrt()
    v=N*g*P[0]
    dt=N*(gp*P[0]-g*u*P[1])
    ddt=N*(gpp*P[0]-(2*gp*u+g*x)*P[1]+g*u*u*P[2])
    return v,dt,ddt, N*m*power(u,m-1)*P[0] if m else A(0)
def static(r,a,L):
    b2=1-a*a
    D=(r-1)**2-b2
    forms=[[A(0) for i in range(4)] for j in range(3)]
    for l in range(1,L+1):
        const=2*l*(l+1)*(A(2**l)/(l*comb(2*l,l)*(2*l+1)))**2
        for m in range(l+1):
            if a==1 and not m:continue
            R,F=exterior(l,m,a,r)
            w=const*kernel(a,l,m)
            for pt,form in zip((5,0,3),forms):
                if pt==5 and m>1: continue
                x=A(pt)/5
                u=(1-x*x).sqrt()
                den=r+ii*a*x
                S=den.real**2+den.imag**2
                Y,T,U,Q=spherical(l,m,pt)
                # Omit global sign. Differentiate u*d_theta Y directly.
                P=(Y*F+ii*a*R*u*T)/den
                dr=(Y*R*(l*(l+1)-a*a*m*m/D)+ii*a*u*T*F/D-P)/den
                dt=(T*F+ii*a*(R*(x*T+u*U)+u*P))/den
                df=ii*(Q*F+ii*a*R*T*m)/den
                vec=[dr*(D/S).sqrt(),dt/S.sqrt(),df*((S-2*r)/(S*D)).sqrt()]
                for j,(i,k) in enumerate(((0,0),(1,1),(2,2),(0,1))):
                    form[j]+=(2 if m else 1)*w*(vec[i]*vec[k].conjugate()).real/(l+1)**2
    l=L+1
    q=A(4)/(r-2)**2*(A(l+2)/(l+1))**3
    need(q<1)
    tail=A(200*(l+1)**3*4**l)/(r*r*(r-2)**(2*l+2))/(1-q)
    for j in range(3):
        for i in range(4):
            forms[j][i]+=A(0,tail.upper())
    print('SUM',r,a.str(5,radius=False),L,'tail',tail.str(4),'axial',forms[0][0].str(15))
    need(forms[0][1].overlaps(forms[0][2]) and all(f[3].contains(0) for f in forms[:2]))
    return forms
results={}
def save(row,values):
    for i,x in enumerate(values):
        need(x.is_finite(),row,i,x)
        need((x.contains(0) and abs(x)<A('1e-25')) or x.rel_accuracy_bits()>=58,row,i,x)
        results[row+(i,)]=x
for spin in '0 1e-40 0.1 0.5 0.9 0.99 0.9999 0.99999999999999999999 1'.split():
    a=A(spin)
    k=[kernel(a,l,m) for l in (1,2) for m in range(l+1)]
    save(('modes',spin),k)
    save(('splits',spin),[sum(i*j for i,j in zip(row,k[2:])) for row in W])
    print('K',spin,*[y.str(14) for y in k])
for r,L in [(6,72),(10,50),(100,26),(1000,18),(100000,14)]:
    for spin in ('0 0.5 0.9 0.99 0.9999 1' if r==10 else '0 1').split():
        pole,e,mid=static(r,A(spin),L)
        row=str(r),spin
        save(('mid',*row),mid)
        diag=pole[:2]+[e[0],e[2],e[1]]
        save(('absolute',*row),diag)
        if spin=='0':base=diag
        rat=[x/y for x,y in zip(diag,base)]
        save(('ratios',*row),rat)
        if spin=='1':
            a,b,c,d=mid
            u=a/base[0]
            v=b/base[1]
            lo=(u+v-((u-v)**2+4*d*d/(base[0]*base[1])).sqrt())/2
            need(0<lo and lo<c/base[1] and rat[4]<min(rat[2:4]))
            save(('floor',str(r)),[r*r*x/pi for x in (rat[-1],lo)])
            print('FLOOR',r,(r*r*rat[-1]/pi).str(20),(r*r*lo/pi).str(20))
        if r==10:
            for mass in (10,4000000,6500000000):
                scale=A(72973525643)*299792458**7/(10**13*(13271244*10**13*mass)**3)
                save(('SI',str(mass),spin),[t*scale for t in diag])
need(len(results)==395)
for name in 'series-a series-b series-c'.split():
    data={}
    for line in Path('evidence/'+name+'.log').read_text().splitlines():
        toks=re.findall(r'\[[^\]]+\]|\S+',line)
        f=toks[0]
        if f=='host':
            p=toks[-2]
            data[p]={}
        if f in ('modes','splits','mid','absolute','ratios','floor','SI'):
            offset=2 if f in ('modes','splits','floor') else 3
            for i,val in enumerate(toks[offset:]):data[p][(*toks[:offset],i)]=A(val)
    for p,d in data.items():
        need(d.keys()==results.keys())
        for tag,v in d.items():need(results[tag].overlaps(v),tag,v,results[tag])
        print('OVERLAP',name,p,len(d))
# Read the printed cells themselves. Check the entire ball against the decimal rounding bin.
count=0
def printed(cell,tag):
    global count
    t=cell.replace('−','-').replace('$','').replace(r'\,10^{','e').replace('}','')
    v=results[tag]
    if t in ('0','1'):need(v.contains(int(t)),t,tag,v)
    else:
        z,_,e=t.partition('e')
        unit=A(10)**(int(e or '0')-len(z.split('.')[1]))
        need(abs(v-A(t))<unit/2,t,tag,v)
    count+=1
doc=Path('tables.tex').read_text()
def rows(part,n):
    table=doc.split(part+'rows}{%')[1].split('\n}')[0]
    table=re.sub(r'\\sci\{([^}]+)\}\{([^}]+)\}',r'\1e\2',table)
    out=[[cell.strip() for cell in line.replace('\\\\','').split('&')] for line in table.splitlines() if '&' in line]
    need(len(out)==n)
    return out
for expected,(r,h,p,q) in zip(('6','10','100','1000','100000'),rows('radius',5)):
    need(r==expected)
    printed(h,('ratios',r,'1',4))
    printed(p,('floor',r,0))
    printed(q,('floor',r,1))
for exp,(spin,*v) in zip('0 0.5 0.9 0.99 0.9999 1'.split(),rows('orientation',6)):
    need(spin.split('^')[0].strip('$')==exp and len(v)==5)
    for i,z in enumerate(v):printed(z,('ratios','10',exp,i))
for j,(label,spin,*v) in enumerate(rows('electron',9)):
    exp=('0','0.9','1')[j%3]
    need(spin.split('^')[0].strip('$')==exp and len(v)==3)
    need(label==((r'$10\,M_\odot$','Sgr A*','M87*')[j//3] if j%3==0 else ''))
    for i,z in zip((0,2,4),v):printed(z,('SI',('10','4000000','6500000000')[j//3],exp,i))
need(count==72,count)
print('PRINTED rounding PASS',count)
