"""Exact rational verification of the all-channel cap test. No numerical packages."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
def atanrec(d,n=35):
    a=sum(Q((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))
    return sorted((a,a+Q((-1)**n,(2*n+1)*d**(2*n+1))))
def ln(z):
    k=z.bit_length()-1
    def unit(v,n=42):
        r=(v-1)/(v+1)
        assert 0<=r<=Q(1,3)
        a=2*sum(r**(2*j+1)/(2*j+1) for j in range(n))
        return a,a+2*r**(2*n+1)/((2*n+1)*(1-r*r))
    return tuple(k*v+w for v,w in zip(unit(Q(2)),unit(Q(z,2**k))))
def enclose(lo,hi):
    v=10**9
    a,b=lo*v//1,-(-hi*v//1)
    assert a+1==b
    return f'[{a//v}.{a%v:09d},{b//v}.{b%v:09d}]'
def main():
    pl,pu=(16*p-4*q for p,q in zip(atanrec(5),atanrec(239)[::-1]))
    print('N  kappa^-1   sup rho_A0 (db/b^2)        caps for db/b^2, db')
    for N in (256,4096,65536,1048576):
        a=Q(1,2*N)
        low,high=ln(2*N+1)
        l,u=ln(2)
        cl,ch=((1-a)/(2+a)*(2*v/(1+2*a)-2*w/3) for v,w in [(low,u),(high,l)])
        for k in (2048,100,8):
            lo,hi=pl*cl/(2*k),pu*ch/(2*k)
            assert hi<2 if k>8 or N<65536 else lo>2
            assert 4*hi<2 if k>8 else 4*lo>2
            print(N,k,enclose(lo,hi),'yes' if hi<2 else 'no','yes' if 4*hi<2 else 'no')
        # Rational endpoint and residual identities, formal series in y=v/b.
        for b in (Q(1),Q(3,2),Q(2)):
            a=1/(b*N)
            c=a*(1+a)
            # Independent subtraction of the actual light residues before expansion.
            u=Q(1,N)
            def D(z):return 1/(u-z)-1/(b-z)
            def light(z,v):return -D(v)*D(-u-v)*(1/(u-z)+1/(u+v+z))
            for v in (-u/3,u/7,-b/11,-b/5,-b/4):
                y=v/b
                residue=(light(v,0)-light(0,v))/(2*D(0)*D(-b)/b)
                assert residue==y/((1-y)*(a-y)*(1+a+y))
            p=[Q(1)]
            for j in range(1,34):p.append((p[-1]+(p[-2] if j>1 else 0))/c)
            # R(y)=2c/[(c-y-y^2)(1-y)(2+y)].
            R=[sum(p[j-i]*Q(2,3)*(1-Q(-1,2)**(i+1)) for i in range(j+1)) for j in range(34)]
            for n in range(1,34):
                t=(R[n]+sum(R[n-i]*(-1)**i for i in range(n+1))-1-(-1)**n)/2
                assert t==sum(p[:n])/c and t>0
                if n==1:assert t/b==b*N/(b+Q(1,N))
            assert 4*R[2]+2*R[1] == 4*(1/c**2+1/c*(1+Q(1,2))+Q(3,4))+2*(1/c+Q(1,2))
    print('PASS 10/12 cap passes for db/b^2, 8/12 for db. 60 independent light-pole subtractions. Positive residuals checked through 33 at three masses per screen.')
if __name__=='__main__':main()
