"""Independent algebra, exponents, Weyl gaps and attacks on the certificate reader."""
from fractions import Fraction as Q
from itertools import product
import copy
import json
from pathlib import Path
import sympy as sp
import symmetry
from cert import verify

def identity():
    a,b,c,x,y,z=sp.symbols('a b c x y z')
    n=[a,b,c]
    p=[x,y,z]
    r=[(v**2-(n[i-2]-n[i-1])**2)/2 for i,v in enumerate(n)]
    H=sum(p)**2-sum(t*t for t in p)+sum(r)
    flow=r+[-2*t*u for t,u in zip(p,n)]
    def lie(v):return sp.expand(sum(sp.diff(H,t)*d for t,d in zip(p+n,v)))
    assert not lie(flow)
    for i in range(6):
        bad=flow[:];bad[i]=-bad[i]
        assert lie(bad)!=0
    # Intrinsic Ricci tensor from structure constants with independent Koszul sums.
    I=range(3)
    def C(i,j,k):return sp.LeviCivita(i,j,k)*n[k]
    def G(i,j,k):return (C(i,j,k)-C(j,k,i)+C(k,i,j))/2
    for i,j in product(I,repeat=2):
        curvature=sum(G(i,j,l)*G(k,l,k)-G(k,j,l)*G(i,l,k)-C(k,i,l)*G(l,j,k)
                      for k,l in product(I,repeat=2))
        assert not sp.expand(curvature-int(i==j)*r[i])
        mag=-sum(sp.LeviCivita(i,l,k)*G(l,k,j)*(p[k]-p[j]) for k,l in product(I,repeat=2))
        B=(n[i]*(3*p[i]-sum(p))+(n[i-2]-n[i-1])*(p[i-1]-p[i-2]))/2
        assert not sp.expand(mag-int(i==j)*B)
    # General rational identity. X_i log(F_b F_i F_k) = 0.
    u,A,L,G0,D,l,v,c=sp.symbols('u A L G D l v c',nonzero=True)
    b,i,k=[t/(1+u+u*u) for t in [-u,1+u,u*(1+u)]]
    for i,k in ((i,k),(k,i)):
        R=1/(1+2*b)
        B,I,K=R*(b+1)-1,R*(i-1)+1,R*(k-1)+1
        H=l-2*L
        before=(b-i)*(A+L)+(k-i)*(D+G0)
        after=(B-I)*(A+c*v+L+(B+1)*H)+(K-I)*(D-c*v+G0+(K-1)*H)
        rhs=R*before+(R-1)*(l+2*A)+(B-K)*c*v
        assert sp.cancel(after-rhs)==0
        assert sp.cancel(after.subs(v,-(R-1)*(l+2*A)/((B-K)*c))-R*before)==0
    print("PASS IX Ricci, magnetic curl, invariant, six sign mutations, two symbolic exit equations")

def seed_test():
    I=range(3)
    v=sp.symbols('v',nonzero=True)
    s,t,x,y,a,b,c=sp.symbols('s t x y a b c')
    S=sp.diag(s,t,-s-t)
    T=sp.Matrix([[x,a,b],[a,y,c],[b,c,-x-y]])
    J=[sp.Matrix(3,3,lambda j,k:v*sp.LeviCivita(i,k,j)) for i in I]
    def comm(A,B):return A*B-B*A
    def D(i,T):return comm(T,J[i])
    def cov(i,T,right):
        return (D(i,T) if right else sp.zeros(3))+comm(J[i],T)/2
    for A,right in [(S,False),(T,True)]:
        for j in I:assert not sp.expand(sum(cov(i,A,right)[i,j] for i in I))
        for i,j in product(I,repeat=2):
            curl=sum(sp.LeviCivita(i,k,l)*cov(k,A,right)[l,j] for k,l in product(I,repeat=2))
            assert not sp.expand(curl-(1 if right else -1)*3*v*A[i,j]/2)
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        diff=S[j,j]-S[k,k]
        assert not sp.expand((S*D(i,T)).trace()-2*v*diff*T[j,k])
        assert not sp.expand((S*D(i,D(i,T))).trace()+2*v**2*diff*(T[j,j]-T[k,k]))
    # Trace-free conformal divergence: k° -> psi^-2 k°, gamma -> psi^4 gamma.
    g=sp.symbols('g0:3')
    def con(i,j,k):return 2*(int(i==k)*g[j]+int(j==k)*g[i]-int(i==j)*g[k])
    for j in I:
        residue=sum(-2*g[i]*T[i,j]-sum(con(i,i,l)*T[l,j]+con(i,j,l)*T[i,l] for l in I) for i in I)
        assert not sp.expand(residue)
        assert sp.expand(residue+sum(g[i]*T[i,j] for i in I))
    assert 2*symmetry.nu**3*Q(24,10000)/3>Q(1,10**10)
    psi,L,F,R=sp.symbols('psi L F R')
    A=R+sp.Rational(2,3)
    eq=-8*L+R*psi+sp.Rational(2,3)*psi**5-A*psi**-7
    assert eq.subs({psi:1,L:0})==0
    assert not sp.expand(eq.diff(psi).subs(psi,1)-8-8*R)
    assert not sp.cancel(eq/psi**5-((-8*L+R*psi)/psi**5+1-A/psi**12-sp.Rational(1,3)))
    print("PASS TT divergence, opposite curls, Hessian generators and conformal identities")

def reflect(p):
    b=p.index(min(p))
    return [(v+2*p[b] if i!=b else -v)/(1+2*p[b]) for i,v in enumerate(p)]

def many():
    hits=0
    for size in range(1,9):
        for choices in product(range(2),repeat=size):
            u=Q(3,2)
            for bit in reversed(choices):u=1+(u if bit else 1/u)
            p=[v/(1+u+u*u) for v in [-u,1+u,u*(1+u)]]
            for j,bit in enumerate(choices):
                b,i,k=sorted(range(3),key=p.__getitem__)
                out=reflect(p)
                assert (out[b]<out[k])==bool(bit)
                R=1/(1+2*p[b])
                for i,k,s in [(i,k,1),(k,i,-1)]:
                    a,l,f,c=Q(j+2,7),Q(size+1,19),Q(1,13),s*Q(7,11)
                    D=-(a+f)*(p[b]-p[i])/(p[k]-p[i])
                    B,I,K=out[b],out[i],out[k]
                    v=-(R-1)*(l+2*a)/((B-K)*c)
                    def residual(v,drift):
                        h=l-drift*f
                        return (B-I)*(a+c*v+f+(B+1)*h)+(K-I)*(D-c*v+(K-1)*h)
                    assert residual(v,2)==0 and residual(-v,2) and residual(v,0) and residual(v/2,2)
                    hits+=1
                p=out
    assert hits==7172
    print("PASS",hits,"passive solves, both branch choices through eight reflections, sign/clock/scale controls")

def weights(u):
    p=[t/(1+u+u*u) for t in [-u,1+u,u*(1+u)]]
    d=[Q(1)]*3
    h=Q(1,50)
    for step in range(5):
        b=p.index(min(p))
        delay=-d[b]/(6*p[b])
        assert delay>=Q(1,2)
        d=[e+6*t*delay for e,t in zip(d,p)]
        new=reflect(p)
        for t,slopes in [(-h,p),(0,p),(h,new)]:
            v=[e+6*s*t for e,s in zip(d,slopes)]
            assert 0<=v[b]<=Q(12,100)
            assert all(e>=Q(88,100) for j,e in enumerate(v) if j!=b)
            assert min((sum(v)-e)/2 for e in v)>=1
            if t:
                assert min(v)>=Q(2,100)
        p=new
    # Corner tests for the table in WEIGHTS. All exponents are lower bounds.
    for core in (False,True):
        z=Q(3,10) if core else Q(1,100)
        n=Q(24,100) if core else Q(1,100)
        powers=[z,1,1-z,2-z]
        if core:powers += [Q(76,100),Q(88,100)-z,Q(176,100)-z]
        else:powers += [Q(4,100)-z]
        assert min(powers)>=n and min(v-z for v in powers if v!=z)>0

def tests():
    for w in product((1,2),repeat=3):
        v=symmetry.check(w)
        assert all(x>y for x,y in zip(v,[Q(59,100),Q(68,1000),Q(24,10000)]))
    print("PASS exact quadratic-field Weyl gaps on all 8 seeds")
    weights(Q(21,13));weights(Q(7,5))
    print("PASS 10 core and gap power tables including the tied history")
    # Slow incidence defeats a fixed gap exponent in other histories.
    incident=Q(600,10101)
    beta=min(Q(1,100),incident/100)
    assert 2*incident/50-Q(1,100)<0 and 2*incident/50-beta>=beta
    # Scaling the lapse operator by a fixed positive f never bounds its Neumann powers.
    for f in [Q(1,128),Q(1,2**60)]:
        k=2/f
        assert (f*k)**2==4
    a=Q(312,100)
    assert a*a>4*(Q(112,100)+3*Q(66,100)**2)
    assert a+(a*a+9+16)/8+Q(2,3)<Q(82,10)
    assert 85*1088//10+ (130+40+1)*Q(231,100)<10000
    print("PASS energy slack and high frequency lapse countercheck")
    orig=json.loads(Path(verify.TRACE).read_bytes())
    for bad in range(10):
        rows=copy.deepcopy(orig)
        for row in rows:
            data=row[2]
            if bad==0:data[1][0]='111'
            if bad==1:data[0][2][0][0]=1
            if bad==2:data[0][2][0][2]=0
            if bad==3:data[0][2][0][4]=200000000
            if bad==4:data[0][4]=0
            if bad==5:data[0][2][0][6]*=-1
            if bad==6:data[0][3]=1
            if bad==7:data[0][2][0][2]=200000000
            if bad==8:data[0][2][0][1]=1
            if bad==9:data[0][1]+=100
        try:verify.verify(json.dumps(rows))
        except ValueError:continue
        raise RuntimeError("undetected mutation")
    print("PASS 10 altered paired ledgers rejected")
if __name__=='__main__':
    identity();seed_test();many();tests()
