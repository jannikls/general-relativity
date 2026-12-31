"""Directed rational checks for OPTICS.md, independently of Lean."""
from spin import Q,I,decimals,ref
from math import floor,ceil,isqrt

def root(x):
    u=10**140
    a=isqrt(floor(x.lo*u*u))
    b=isqrt(floor(x.hi*u*u))+1
    assert 0<a<=b and a*a<=x.lo*u*u<=x.hi*u*u<b*b
    return I(Q(a,u),Q(b,u))

def verify(beta):
    M=10**38
    L=2*(1-root(I('0.19')))*M/999
    K=4*L**2
    P2=beta*K
    h=Q('.001')
    q=Q('.00068417663936')
    assert Q('1e-80')<=beta.lo<beta.hi<Q('2e-80')
    assert K.hi*Q('1e-80')**2<beta.lo
    assert (Q(27,10))**200>10**80+1
    for A,limit in [(1,Q('.000063184628')),(Q('117.2502'),q),(Q('250.98407'),Q(1,999))]:
        val=2*root(A*P2)
        assert val.hi<limit
        print('2P at product',A,decimals(val,21))
    assert q-Q('.000063184628')==Q('.00062099201136')
    assert 1-h-400*Q(1,999)-Q('.4')>Q('.198')
    j=h-q
    assert (1-j+Q('1e-12'))*Q('.000315923136535')+400*j*10**2*beta.hi<j
    assert (2*root(100*beta*L**2)).hi<Q('.000315923136535')
    crit=Q(1,999)**2/(4*P2)
    assert Q('250.98407')<crit.lo<crit.hi<Q('250.98408')
    assert (2*root(Q('250.98408')*P2)-Q('250.98408')*beta).lo>Q(1,999)
    print('critical sufficient product 1/(4·999²·P8²)',decimals(crit,15))
    # A* = A0 + 1e-68 is already enough. Rationalize sqrt difference.
    assert 4*Q('1e-68')*P2.lo/Q('.003')>251*beta.hi
    assert (2*root(251*P2)).hi+Q(1,999)<Q('.003')
    B=Q('250.98408')*beta
    P=root(B*K)
    assert B.hi<P.lo and K.hi*Q('1e-80')**2<B.lo
    mass=2*P-B
    assert mass.hi<Q('.002')
    # At a first zero, h ≤ (.999+400B) m + .4B, h ≥ .999 m.
    gap=(mass-Q(1,999))/K
    other=(mass-(h-Q('.4')*B)/(1-h+400*B))/K
    assert Q('1.7356e-82')<gap.lo<=other.hi<Q('1.7360e-82')
    assert other.hi<(B/P).lo
    print('gap in units 1e-82',decimals(I(gap.lo,other.hi)*10**82,14))
    for delta,sign in [(Q('1.7360e-82'),-1),(Q('1.7356e-82'),1)]:
        m=mass-delta*K
        lower=(1-h)*m-h
        upper=(1-h+400*B)*m+Q('.4')*B-h
        if sign==-1:
            assert upper.hi<0
        else:
            assert lower.lo>0
        print('velocity test at gap',delta*10**82,'x 1e-82',decimals(I(lower.lo,upper.hi),25))
    # Test sharpness of the uniform signed bound versus the original comparator.
    ps=q*q/(4*P2)
    assert Q('117.2502')<ps.lo<ps.hi+Q('1e-21')<Q('117.25021')
    print('signed sufficient product',decimals(ps,15))
    count=10**49
    delta=Q('1e-50')
    cap=K/count
    refB=100*beta
    assert (L**2).lo*delta**2>refB.hi
    assert count*beta.lo>cap.hi*delta**2 and 118*count*beta.hi<cap.lo
    loss=118*count*beta.hi+cap.hi*delta+refB.hi/delta
    assert q+(2*root(118*P2)).hi<Q('.002')
    assert loss<Q('3e-28')<4*P2.lo*Q('1e-21')/Q('.002')
    A=Q('117.25021')
    excess=2*root(A*P2)-count*A*beta-cap*delta-refB*(1/delta-1)-q
    assert excess.lo>Q('1e-12')
    print('signed excess above Q at 117.25021, N=1e49',decimals(excess,22))
    # A continuous source can pass the terminal test and turn before .26.
    f=Q('.004')
    assert f<K.lo
    assert f*(Q('.26')-(1-Q('.30')))<0
    assert 1-h-f/(1-f)>Q('.99') and Q('.26')*f*Q('.99')>h
    print('PASS terminal-only comparator counterexample, D > .99, turn before .26')
    return crit

if __name__=='__main__':
    verify(ref())
