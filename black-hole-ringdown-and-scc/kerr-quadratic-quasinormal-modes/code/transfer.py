"""Leading inner Wronskian integral. Independent of the finite-spin solver."""
import sys,math,platform
from angular import *
from throat import leading
from collections import defaultdict
from functools import lru_cache
I=C(0,1)
one=Poly([1]); Z=Poly([0,1])
rho=R(7)/10
def cnorm(f,r=1):return plus(sum((mag(z)*r**j for j,z in enumerate(f.coeffs())),R(0)))
def calc(index=0):
    global d,D,P0,Q
    par=eig(2,C(1),66,1)[0]
    chi=eig(4,C(2),76,index+1)[index]
    d=(C(19)/4-par[0]).sqrt()
    D=(C(103)/4-chi[0]).sqrt()
    P0=d+I/2
    p,err,norm=parent_poly(par)
    vals=[p,p.derivative()]
    h=Poly([x*(-1)**k for k,x in enumerate(p.coeffs())])
    vals+=[h,h.derivative()]
    v=chi[1]
    y=sum((a*b for a,b in zip(basis(4,len(v)),v)),Poly([]))
    n=sum(abs(z)**2 for z in v)
    v0=pad(v[index],chi[2])
    f=(n+R(0,4*chi[2])).sqrt()*v0/abs(v0)/pad(sum(z*z for z in v),4*chi[2])/norm
    check(n<2,'eigenvector norm')
    nq=180
    nodes=[R.legendre_p_root(nq,k,weight=True) for k in range(nq)]
    Q=[]
    for mode,name in enumerate(('direct.txt','mixed.txt')):
        @lru_cache(None)
        def moment(l,j,k):
            # integral of leading source with the dual m=4 fundamental
            g=3*mode
            H=vals[j]*vals[k]*Z**l
            s=sum(2*R.pi()*w*y(x)*H(x)/((1-I*x)**7*(1+I*x)**g) for x,w in nodes)
            ell=R(5)/4
            eq=32*R.pi()*cnorm(y,ell)*cnorm(H,ell)*4**(7+g)*R(2)**(-2*nq)
            ep=err*(cnorm(vals[j])+cnorm(vals[k])+err)
            rem=8*ep+4*chi[2]*(cnorm(H)+ep)
            return f*pad(s,eq+rem)/2**(26+mode)
        groups=[]
        for j,pol in enumerate(leading(name)):
            row=defaultdict(lambda:C(0))
            for (g,k,l,e,x,*powers),z in pol.terms():
                a,b=[i for i,n in enumerate(powers) for _ in range(n)]
                row[k,l]+=int(z)*I**g*par[0]**e*moment(x,a,b)
                check(k<=6+j,'degree')
            groups.append(row)
        Q.append(groups)
    print('deltas',d.str(20),D.str(20),flush=True)

def polys(P):
    # F = residual parent after extracting (y-1)^alpha (y+1)^beta.
    # G=z(1-z) dF/dz. The regularized numerator has no denominators in z.
    L=(-2+I*P)*(1+Z)+(-2-2*I)*(1-Z)
    out=[]
    for groups in Q:
        result=[Poly([]) for _ in range(3)]
        for j,row in enumerate(groups):
            num=sum((v*P**l*(1+Z)**k*(1-Z)**(6+j-k) for (k,l),v in row.items()),Poly([]))
            for u in range(j+1):
                result[u]+=num*(4*Z)**(2-j)*math.comb(j,u)*2**u*L**(j-u)*(R(1)/1024)
        out.append(result)
    return out

def params(P,child):
    s,m,t,h=(-2,4,2*P,D) if child else (2,2,P,d)
    return C(1)/2+I*(t-h),C(1)/2+I*(t+h),1-s-I*(m-t)

def branches(P,child,inf):
    A,B,c=params(P,child)
    if not inf:return [(A,A,c-B,c,C(1))]
    def sector(a,b):
        def gam(q):
            return (q+4).gamma()/q/(q+1)/(q+2)/(q+3)
        def rg(q):
            return (q+4).rgamma()*q*(q+1)*(q+2)*(q+3)
        factor=gam(c)*gam(b-a)*rg(c-a)*rg(b)
        return a,a,c-b,1+a-b,factor
    return [sector(A,B),sector(B,A)]

def expnts(P):
    sigma=2+2*I*P
    alpha=2-I*(2-P)
    return 2*alpha-10,2-2*sigma,C(2)**(2*sigma-3)

def major(P):
    Qp=polys(P)
    def hyp(a,b,c):
        # Majorize both U and x U' in l1 at radius 7/10.
        check(max(mag(a),mag(b),mag(c))<14,'majorant')
        t=R(1);m=R(0)
        for j in range(200):
            m+=(j+1)*t
            t=plus(t*rho*mag(a+j)*mag(b+j)/((j+1)*abs(c+j).lower()))
        return plus(m+201*t*10)
    Z0,W0,fac=expnts(P)
    total=R(0)
    for inf in (False,True):
        powers=branches(P,False,inf)
        children=branches(P,True,inf)
        b0=Z0 if inf else W0+children[0][0]+2*powers[0][0]
        m=hyp(-b0,C(1),C(1))
        # w exponent equals -1/2 plus a pure imaginary shift (d,D real).
        check((Z0+9).real>1,'lower endpoint')
        for child in children:
            a,b,c,h,f=child
            for power in powers:
                for other in powers:
                    bound0=m*mag(f)*hyp(b,c,h)
                    for t,u,v,e,g in (power,other):
                        bound0*=mag(g)*hyp(u,v,e)*2*(1+mag(t))
                    total+=mag(fac)*bound0*sum(cnorm(z,2) for q in Qp for z in q)
    return plus(total)

def moment_integral(P,N):
    Z0,W0,fac=expnts(P)
    vals=[C(0),C(0)]
    def mul(a,b):return (a*b).truncate(N)
    def hyp(a,b,c):
        V=[C(1)]
        for j in range(N-1):
            V.append(V[-1]*(a+j)*(b+j)/((j+1)*(c+j)))
        return Poly(V)
    def pieces(power,inf):
        a,b,c,h,f=power
        U=hyp(b,c,h)*f
        G=-(1-Z)*(a*U+Z*U.derivative()) if inf else Z*((1-Z)*U.derivative()-a*U)
        return U,G
    Qp=polys(P)
    half=C(1)/2
    for inf in (False,True):
        powers=branches(P,False,inf)
        children=branches(P,True,inf)
        u=Z0 if inf else W0+children[0][0]+2*powers[0][0]
        base=hyp(-u,C(1),C(1))
        qs=Qp if not inf else [[sum((c*(1-Z)**j for j,c in enumerate(p.coeffs())),Poly([])) for p in row] for row in Qp]
        for j,p in enumerate(powers):
            a,g=pieces(p,inf)
            for k in range(j,len(powers)):
                b,h=pieces(powers[k],inf)
                H=[mul(a,b),(mul(a,h)+mul(b,g))*(R(1)/2),mul(g,h)]
                num=[sum((mul(v,w) for v,w in zip(row,H)),Poly([])) for row in qs]
                for child in children:
                    t=mul(base,pieces(child,inf)[0])
                    exp=1+(W0+child[0]+p[0]+powers[k][0] if inf else Z0)
                    for m,v in enumerate(num):
                        co=mul(t,v).coeffs()
                        start=0 if inf else 8
                        if not inf:
                            check(all(z.contains(0) for z in co[:8]),'horizon Laurent part',co[:8])
                        r=C(0)
                        for l in range(len(co)-1,start-1,-1):r=half*r+co[l]/(exp+l)
                        vals[m]+=(1 if j==k else 2)*fac*(half**(exp+start))*r
    return vals

def eval_node(j,L,N):
    z=(2*R.pi()*I*j/L).exp()
    return [(v.real.str(70),v.imag.str(70)) for v in moment_integral(P0+R('.004')*z,N)]
def certify():
    from multiprocessing import get_context
    # Analyticity on the full detuning disk. All shifted hypergeometric
    # denominators are separated from nonpositive integers by major().
    M=major(pad(P0,R('.04')))
    print('weighted l1',M.str(6),flush=True)
    N=620; L=96; h=R('.004')
    rem=plus(2048*M*(R(5)/7)**N)
    alias=plus(2048*M*(h/R('.04'))**L/(1-(h/R('.04'))**L))
    print('integral remainder',rem.str(6),'DFT alias',alias.str(6),flush=True)
    circle=[(2*R.pi()*I*j/L).exp() for j in range(L)]
    with get_context('fork').Pool(1) as pool:
        V=[[C(*a),C(*b)] for a,b in pool.starmap(eval_node,[(j,L,N) for j in range(L)])]
    for name,v in [('direct',[a for a,b in V]),('mixed',[b for a,b in V]),('total',[a+b for a,b in V])]:
        coef=[pad(sum(y*z.conjugate()**j for y,z in zip(v,circle))/L,rem+alias) for j in range(L)]
        check(coef[0].contains(0),'pole model zero',coef[0])
        x=R('.0005')/h
        tail=plus((sum(abs(y)*x**(j-1) for j,y in enumerate(coef) if j>=2)+alias/x)/h)
        slope=coef[1]/h
        print(name,'slope',slope.str(16),'higher',tail.str(8),'gap',(abs(slope)-tail).str(10),flush=True)
        check(abs(slope)>tail,'zero isolation')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=300
    calc(int("five" in sys.argv))
    if 'trial' in sys.argv:
        print(major(pad(P0,R('.04'))))
        print(moment_integral(P0,430))
        print(moment_integral(P0+R('.0001'),430))
    else:certify()
