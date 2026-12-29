"""Fresh proof of four boxes. First-order univariate Arb series and Carlson RF/RD/RJ."""
import csv
from fractions import Fraction
from flint import arb as b, acb, arb_mat as mat, arb_series as ser, ctx, fmpq
from verify_4orbits import R
ctx.dps=238
ctx.cap=2
def dec(x):
    t=Fraction(x)
    return b(fmpq(t.numerator,t.denominator))
spin=dec('.99999')
h=(1-spin*spin).sqrt()
def real(x):
    assert x.imag.contains(0) and x.real.is_finite()
    return x.real
def complete(k):
    t=k[0]
    assert 0<t<1
    K=real(acb.elliptic_rf(0,1-t,1))
    E=K-t*real(acb.elliptic_rd(0,1-t,1))/3
    return ser([K,k[1]*(E/(1-t)-K)/(2*t)]),ser([E,k[1]*(E-K)/(2*t)])
def dn(n,k,P,K,E):
    return (n*E+(k-n)*K+(n*n-k)*P)/(2*(k-n)*(n-1)*n)
def third(n,k,K,E):
    p,t=n[0],k[0]
    assert p<1 and not p.contains(0) and not (p-t).contains(0)
    P=K[0]+p*real(acb.elliptic_rj(0,1-t,1,1-p))/3
    return ser([P,n[1]*dn(p,t,P,K[0],E[0])+k[1]*(P-E[0]/(1-t))/(2*(p-t))])
def model(p,e,x):
    a=ser([spin])
    z=1-x*x
    A,B=p/(1-e),p/(1+e)
    def ratio(r,k):
        return R(a,1,x*k,z*k*k,r)/((r*r-2*r+a*a)*(r*r+a*a*z))+1
    def diff(k):return ratio(A,k)-ratio(B,k)
    c=diff(0)
    lin=(diff(1)-diff(-1))/2
    quad=diff(1)-c-lin
    discr=lin*lin-4*c*quad
    assert discr[0]>0
    roots=[(-lin+s*discr.sqrt())/(2*quad) for s in (1,-1)]
    k=roots[0]
    assert 0<k[0]<roots[1][0] and ratio(A,k)[0]>0
    E=1/ratio(A,k).sqrt()
    L=x*k*E
    loss=1-E*E
    W=k*k*E*E+a*a*loss
    Q=z*W
    # Divide by (r-A)(r-B) using the leading three coefficients
    V=2-loss*(A+B)
    U=V*(A+B)+loss*A*B-(Q+L*L+a*a*loss)
    disc=V*V+4*loss*U
    assert disc[0]>0
    C,D=[(V+s*disc.sqrt())/(2*loss) for s in (1,-1)]
    assert 0<E[0]<1 and L[0]>0 and Q[0]>0
    assert A[0]>B[0]>C[0]>1+h>1>D[0]>0 and (2*E*B-a*L)[0]>0
    n=(B-A)/(B-D)
    m=n*(D-C)/(A-C)
    t=a*a*loss*z/W
    K,F=complete(m)
    T,G=complete(t)
    P=third(n,m,K,F)
    r=D+(A-D)*P/K
    rr=2*D*r-D*D+(A-D)**2*(P+n*dn(n,m,P,K,F))/K
    def pole(q):
        j=n*(D-q)/(A-q)
        return (1-(A-D)*third(j,m,K,F)/((A-q)*K))/(D-q)
    minus,plus=pole(1-h),pole(1+h)
    i0=(plus-minus)/(2*h)
    i1=i0+(plus+minus)/2
    i2=1+2*i1-a*a*i0
    gamma=E*(rr+2*r+a*a*z*(1-G/T)/t)+4*E*i2-2*a*L*i1
    up=L*third(z,t,T,G)/T+a*(2*E*i1-a*L*i0)
    ur=b.pi()*(loss*(A-C)*(B-D)).sqrt()/(2*K)
    ut=b.pi()*W.sqrt()/(2*T)
    assert gamma[0]>0
    out=[ur/gamma,ut/gamma,up/gamma,E,L,Q,B-C,B-1-h]
    assert all(v.prec==2 and all(v[j].is_finite() for j in (0,1)) for v in out)
    return out

def boxes():
    rad=dec('1e-100')
    tgt=[dec(s)+b(0,dec('1e-108')) for s in ['.002699949069','.122881800387','.397185344945']]
    with open('orbits.csv') as file:rows=list(csv.DictReader(file))
    assert len(rows)==4
    last=b(0)
    for i,row in enumerate(rows,1):
        center=[dec(row[s]) for s in 'pex']
        box=[v+b(0,rad) for v in center]
        assert box[0]>0 and 0<box[1]<1 and 0<box[2]<1
        f=model(*[ser([v]) for v in center])
        cols=[model(*[ser([v,int(j==k)]) for j,v in enumerate(box)]) for k in range(3)]
        assert cols[0][3][0]>last
        last=cols[0][3][0]
        def derivative(off):return mat([[v[j][1] for v in cols] for j in range(off,off+3)])
        J,H=derivative(0),derivative(3)
        def mid(A):return mat([[A[j,k].mid() for k in range(3)] for j in range(3)])
        Y=mid(mid(J).inv())
        assert all(not M.det().contains(0) for M in [Y,J,H])
        S=mat([[int(j==k) for k in range(3)] for j in range(3)])-Y*J
        correction=Y*mat([[f[k][0]-tgt[k]] for k in range(3)])
        print('row',i,'E gap exterior detH J3',*(v.str(21) for v in [last,cols[0][6][0],cols[0][7][0],H.det(),J.det()/H.det()]))
        for j in range(3):
            q=sum(abs(S[j,k]).upper() for k in range(3))
            hold=abs(correction[j,0]).upper()/rad+q
            print('  row sum, inclusion fraction',q.str(7),hold.str(10))
            assert q<1 and hold<1
if __name__=='__main__':boxes()
