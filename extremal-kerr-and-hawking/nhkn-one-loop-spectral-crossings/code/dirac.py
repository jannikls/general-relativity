"""Count the eigenvalues of the UNSQUARED first-order
system by spectral flow across a symmetric interval.
"""
from functools import lru_cache
from math import comb, factorial
from flint import ctx, arb
ctx.prec=448

class Unresolved(ArithmeticError):
    pass

@lru_cache(None)
def jacobi(m,j,l):
    # Leading, subleading and squared norm of P_n^(a,b)(2u-1), dx=2du.
    a,b=abs(m+j),abs(m-j)
    n=l-max(m,j)
    if n<0:return None
    h=arb(2*factorial(n+a)*factorial(n+b))/(2*l+1)/factorial(n)/factorial(n+a+b)
    k=comb(2*l,n)
    return k, -arb((n+b)*comb(2*l-1,n-1))/k if n else arb(0), h

def xpair(m,j,l):
    w=jacobi(m,j,l)
    if not w:return arb(0),arb(0)
    k,v,h=w
    K,V,H=jacobi(m,j,l+1)
    return 2*(v-V)-1,2*k*(H/h).sqrt()/K

@lru_cache(None)
def layer(m,l):
    x,X=xpair(m,1,l)
    y,Y=xpair(m,2,l)
    d=arb(l*(l+1)-2).sqrt()
    D=arb((l+1)*(l+2)-2).sqrt()
    # [eth,x]=sin(theta) in the two different Jacobi bases.
    return x,y,d,d*(x-y),X,Y,D*X-d*Y,d*X-D*Y

def endpoint(m,t,e,N=74,control=None):
    """Number of eigenvalues D<e for t<1/2. N is number of retained l's."""
    t,e=arb(t),arb(e)
    q=((1-2*t)/(1-t)).sqrt()
    k=3/(2*q)
    A=m*(2-3*t)
    B=2*m*(1-t)*q
    if control=='drop_sine': A=arb(0)
    if control=='omit_cos': B=arb(0)
    c2=e+k*k-arb(9)/4+4*(m*t)**2
    if c2<0:return 0
    if not c2>0:raise Unresolved("indeterminate threshold")
    w=c2.sqrt()
    n=m+N
    norm=m*(2-3*t)
    gap=(k*k+(n-1)*(n+2)).sqrt()-norm-w
    if not gap>0:raise Unresolved("infinite tail not separated")
    penalty=norm**2/gap
    # Dummies for missing l=1 second component are NOT counted.
    def relative(index_end,shift):
        a,b,d=shift,arb(0),shift
        index=0
        for l in range(n-1,m-1,-1):
            x,y,r,v,X,Y,V,U=layer(m,l)
            if l!=n-1:
                f,g,h,i=-B*X,-A*V,-A*U,B*Y
                # minus link times inverse pivot times transposed link
                a,b,d=(-(d*f*f-2*b*f*g+a*g*g)/det,
                       -(d*f*h-b*(f*i+h*g)+a*g*i)/det,
                       -(d*h*h-2*b*h*i+a*i*i)/det)
            a+=-k-B*x-index_end
            if l==1:
                if not (a<0 or a>0):raise Unresolved("scalar pivot")
                index+=int(a<0)
                break
            b+=r-A*v
            d+=k+B*y-index_end
            det=a*d-b*b
            if det<0:index+=1
            elif det>0 and a+d<0:index+=2
            elif not(det>0 and a+d>0):raise Unresolved("Dirac block")
        return index
    def at(wall):
        lo,hi=relative(wall,penalty),relative(wall,-penalty)
        if lo!=hi:raise Unresolved("tail signs disagree")
        return lo
    return at(w)-at(-w)

def isolate(m,j,h,ii,jj,digits=74):
    lo,hi=ii*10**(digits-2),jj*10**(digits-2)
    def count(k):return endpoint(m,arb(k)/10**digits,arb(h)/4)
    assert (count(lo),count(hi))==(j,j+1)
    while hi-lo>1:
        mid=(lo+hi)//2
        if count(mid)==j:lo=mid
        else:hi=mid
    assert (count(lo),count(hi))==(j,j+1)
    # Check with different and longer tail.
    assert [endpoint(m,arb(k)/10**digits,arb(h)/4,101) for k in (lo,hi)]==[j,j+1]
    t=(arb(lo)+arb(1)/2+arb(0,'0.5'))/10**digits
    s=(t/(1-t)).sqrt()
    q=(1-s*s).sqrt()
    return lo,hi,(t,s,q,s.asin())

def rounded(x,n):
    y=x*10**n
    k=int((y+arb(1)/2).floor().unique_fmpz())
    assert abs(y-k)<arb(1)/2
    return str(k//10**n)+'.'+str(k%10**n).zfill(n)

def roots(verbose=True):
    from spectrum import operator
    out=["m rank four_D lo_times_10^74 hi_times_10^74 s_68 q_68 chi_68".replace(" ",chr(9))]

    ctx.prec=448
    if verbose:print('Arb',ctx.prec,'bits, unsquared Dirac spectral flow, two truncations')
    result={}
    for m,j,h,i,k in [(3,0,9,0,12),(2,0,1,0,12),(2,0,0,1,12),
                      (2,1,9,20,40),(2,1,1,20,40),(2,1,0,20,40),
                      (1,0,0,45,49),(1,0,1,38,45)]:
        lo,hi,row=isolate(m,j,h,i,k)
        result[m,j,h]=row
        ctx.prec=640
        for depth in (64,82):
            assert [operator(m,arb(a)/10**74,depth)(arb(h)/4) for a in (lo,hi)]==[j,j+1]
        ctx.prec=448
        out.append(chr(9).join(map(str,[m,j,h,lo,hi,*[rounded(x,68) for x in row[1:]]])))
        if verbose: print('PASS m',m,'rank',j,'4D',h,'spin',rounded(row[1],68))
        for label,a in zip(['t','s','q','chi'],row):
            assert a.rad()<arb('1e-68')

    return result,chr(10).join(out)+chr(10)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Python assertions required')
    print(roots(False)[1],end='')
