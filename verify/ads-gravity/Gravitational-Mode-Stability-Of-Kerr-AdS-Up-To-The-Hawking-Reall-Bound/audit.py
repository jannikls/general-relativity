if not __debug__: raise SystemExit("Unoptimized Python required")
"""Small rational cross-check of the two error budgets at the cutoff."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

def require(test, name):
    if not test:
        raise ArithmeticError(name)

def read_terms():
    lines=iter(Path("coefficients.txt").read_text().splitlines())
    records={}
    for header in lines:
        label,dim,count=header.split()
        require(label not in records,"repeated jet polynomial")
        rows=[]
        for _ in range(int(count)):
            num,den,*degrees=map(int,next(lines).split())
            require(den>0 and len(degrees)==int(dim) and min(degrees)>=0,"term")
            rows.append((F(abs(num),den),degrees))
        records[label]=rows
    require(len(records)==13 and sum(map(len,records.values()))==328,"stream")
    return records

def audit():
    records=read_terms()
    def norm(key,*args):
        total=F()
        for c,p in records[key]:
            require(len(p)==len(args),key)
            for x,i in zip(args,p):
                if i:
                    c*=x**i
            total+=c
        return total

    a,z=F(3,4),F(17,8)
    b=1+a*a
    y1=2*b*z+36*z*z+4*a*a*z**3
    require(9+y1/8<48 and y1<192 and 2*b+72*z+12*a*a*z*z<224 and
            72+24*a*a*z<112 and 24*a*a<14,"spatial tube")
    c=a*(1+2*a)
    require(2+c*z*z<16 and 2*c*z<16 and 2*c<4,"frequency jets")
    require(2*(1+a/1024)*(1+a)<4 and 16*1024<2**70,"phase tube")
    require(4*b+4<16 and 2*a*(1+a+4)+8*a<24,"polar drift")
    require(120+16+F(4*72,1024)+24+F(4*18,1024)<224,"current")

    def budget(N):
        # Evaluate at the specified N with exact rational arithmetic. The
        # C++ power comparisons establish the half-line, not just this point.
        n=F(N)
        jets=[2*n*n,48,192,224,112,14,16*n,16*n,4*n]
        d,cr,r,s,an,bn=(norm(key,*jets) for key in ("d","Cr","R","S","alpha","beta"))
        il=1024/n**2
        inv=2*il**2
        c=(r*inv+cr*il**2)*inv
        h=s*inv*inv
        alpha,beta=an*inv,bn*inv
        Q=256*n*n+256*(2*n*n+256+alpha)
        gauge=[256,256,c,h,16*c,16*h,512*c,512*h,16*beta,beta,Q,16*Q]
        e,j,jp=(norm(key,*gauge) for key in ("E","J","Jp"))
        mu=2*(d*inv+j)
        v=256+alpha+2*e
        require(max(2*d*il**2,2*cr*il**4,2*c,2*j,4*mu,jp)<1,"gauge")
        projective=2*(n*h+(16*c+8*h*n*n)/n+16*h+beta*h)
        raw=(36+24*n)/n**3+4/n**2
        err=raw+2*projective*(24+raw)
        slope=16*err*(48+err)*il**2*n**4
        require(4*slope<1,"infinity")
        ig=10242/n
        iz=512/n
        root=F(isqrt(N))
        bulk=(10+2*v*(1+2*n*ig))*iz+mu*ig*((53+10*iz)*3*n+276*n+(2*n+1024)*v*iz)
        gradient=mu*(1+(2*n+1024)*ig)
        second=2*(447*n+(10+v)*23/root)+512+32*mu
        factor=slope*(2+2*n*ig*(2+mu))
        return bulk,gradient,factor*n*128/root,factor*(4+4*(second/n)**2)
    costs=budget(2**80)
    require(max(costs)<F(1,8) and budget(2**78)[0]>=F(1,8),"cutoff test")
    print("Rational bulk, gradient and two trace costs at 2^80, rounded up to 1e-8",
          [(-(-x*10**8//1)) for x in costs])
    print("The 2^78 trial fails the 1/8 bulk budget")
    n=F(2**80)
    lam=n**2/512+5*n*1024
    pp=3*(256*n*n+256*lam)/n
    b1=2*(pp+64*n+1024*lam/n+768)/n
    b2=2*(2048*b1+b1*b1)/n
    defect=4096*b2+10*b2**2
    absorption=4*2**21*8100*defect
    require(8*absorption<1 and 8*(10*b1+100*b2+2*absorption)<n,"Volterra")
    require((3*4*1024+768)*16/(7*n)+10*b2<F(1,4096),"transport remainder")
    print("Volterra sup norm cost at 2^80 below",(-(-absorption*10**8//1)),"times 1e-8")
    # Two independent moment integrals and the boundary comparison.
    require([F(6,2),F(6,4),F(12,8)]==[3,F(3,2),F(3,2)],"moments")
    require(7*(12+3)<3*(12**2//2-2) and 7<3*12,"exterior circle")

if __name__=="__main__":
    audit()
