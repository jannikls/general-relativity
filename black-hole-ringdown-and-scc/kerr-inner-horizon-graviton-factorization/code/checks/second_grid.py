"""Independent finite-cell enclosure. Separate frequency grid, no target code or logs."""
from flint import arb as A,ctx
from math import ceil
from pathlib import Path
assert __debug__
table={500:(21,460,950,9350,'0.005704','0.002960','1.94'),900:(8,705,1010,2690,'2.269e-5','8.77e-10','2.90e-7'),
       956:(7,795,990,2100,'4.945e-6','5.34e-12','5.34e-12'),990:(5,921,1000,1500,'2.121e-6','1.453e-9','3.21e-15')}
def evaluate(sp):
    a=A(sp)/1000; d=(1-a*a).sqrt(); pi=A.pi()
    k=d/(2*(1-d)); f=1/(8*pi*pi*(1-d)*k*k)
    u=a/(1-d); q=a/(1+d); end=u+16*k
    cutoff,b1,b2,stop,O,T,R=table[sp]
    assert 0<q<A(b1)/1000<A(b2)/1000<u<A(stop)/1000<end
    def exterior(l,w):
        rate=2*pi/k-5/w
        assert rate>0 and w-u>k
        return 800*f*w*(l+w)**4*(-2*pi*(w-u)/k).exp()/rate
    L=A(101); g=((L+1)/L)**5; B=(d/8).exp()*(5*A(1).exp()*d/48)**(A(3)/5)
    assert B*g<1 and g*(-pi/(2*k)).exp()<1
    low=300*f*L**5*k*A(10).sqrt()/pi*(pi*a/d).exp()*B**101/(1-g*B)
    far=exterior(L,L/4)/(1-g*(-pi/(2*k)).exp())
    infinite=low+far
    cost=0; raw=infinite; high=infinite; cells=use=0
    def part(l,sign,start,finish):
        # sign = m/2. Uniform grid in omega, split at endpoints and cusp.
        nonlocal cells,use
        eta=2*l+1; v0=A(l)*(l+1)
        n=ceil(float((finish-start)/k)*(255 if l<=10 else 71 if l<=24 else 12))+1
        dw=(finish-start)/n; center=sign*u
        assert finish>start and n>0
        pos=finish>center
        assert start>=center or finish<=center or (finish-center).contains(0) or (start-center).contains(0)
        cells+=n; total=0
        for j in range(n):
            left=start+j*dw; right=start+(j+1)*dw
            x,y=(left-center,right-center) if pos else (center-right,center-left)
            c=a*right
            G=(eta**2+(c*(c+4))**2)*(pi/(2*eta)+((v0+4*c+eta+A(1)/4).sqrt()+A(1)/2)/eta**2)
            X=x*pi/k; Y=y*pi/k
            therm=x/(2*X).expm1() if x>0 else k/(2*pi)
            beta2=v0-A(31)/4-4*c-(15*right**2+c*c)/2
            if beta2>A(25)/4:
                beta=beta2.sqrt()
                # Exact gamma quotient evaluated via duplication and lower Stirling.
                p=(1-4/beta2).sqrt()
                for z in [A(1)/2,A(3)/2]:p*=(beta-z)/(beta+z)
                m=p*((2*left-2*sign*a)*pi/d-right*d+2*beta*((4*beta/(right*d)).log()-1)).exp()
                if m>1:
                    use+=1
                    tau=1/(m+1)
                    cap=y/Y.tanh()*tau+(x/X.sinh() if x>0 else k/pi)*tau.sqrt()
                    therm=therm.min(cap)
            total+=G*therm
        return total*f*dw
    for l in range(2,101):
        rest=exterior(A(l),end)+part(l,-1,A(0),end)
        if l>=8 or l>cutoff:
            whole=rest+part(l,1,q,u)+part(l,1,u,end)
            if l>=8:raw+=whole
            if l>cutoff: high+=whole
        if l<=cutoff:
            cost+=rest+part(l,1,q,A(b1 if l==2 else b2)/1000)+part(l,1,A(stop)/1000,end)
    print(ctx.prec,sp,'cells',cells,'M>1',use,'O',cost.str(14),'T',high.str(14),'raw8',raw.str(14),'101+',infinite.str(14),flush=True)
    assert cost<A(O) and high<A(T) and raw<A(R)
    for charge,limit in zip((cost,high,raw),(O,T,R)):
        assert charge*2>A(limit)
    print('REJECT doubled O, T, raw8 and inverse B ratio',sp,flush=True)
    assert g/B>1
for ctx.prec in (256,512):
    for sp in table:evaluate(sp)
