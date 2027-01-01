"""Positive s and t poles. Prefixes and checks are rational, decimals display only."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sys
from flint import fmpq as Q, fmpq_poly as P, arb, ctx
from math import comb
from hashlib import sha256
ctx.threads=1
ctx.prec=128
N=int(sys.argv[1]) if len(sys.argv)>1 else 1024
assert N>=10
# Two independent constructions: full polynomial residues after canceling the
# last Pochhammer factor, and logarithmic derivatives of the product.
u=P([0,1])
def mul(A,B):
    return [sum(A[i]*B[j-i] for i in range(j+1)) for j in range(3)]
def power(A,k):
    z=[Q(1),Q(0),Q(0)]
    for _ in range(k):z=mul(z,A)
    return z
def digest(numbers):
    return sha256(('|'.join(str(q) for q in numbers)+'\n').encode()).hexdigest()
def dec(x):return arb(x).str(14)
H=H2=H3=H4=H31=Q(0)
sums=[[Q(0)]*4 for _ in range(3)]
prefix=[Q(0)]
prod=P([1])
for n in range(1,N+1):
    r=Q(1,n)
    H31+=H*r**3
    H3+=r**3
    H4+=r**4
    prev=H
    beta=[r**2,2*H*r**2,(2*H**2-H2)*r**2]
    sjet=[Q(2),Q(0),Q(0)] if n==1 else [Q(1),Q(n,n-1),-Q(n,(n-1)**2)]
    tjet=[Q(1),Q(n,n+1),Q(1,n+1)]
    H+=r
    H2+=r**2
    prefix.append(H2)
    for k in range(3):
        rs,rt=[mul(beta,power(jet,k)) for jet in (sjet,tjet)]
        if n<=64:
            if n==1:ps=P([2**k])
            else:
                den=(u+n-1)**k
                rem,tail=divmod(prod**2,den)
                assert not tail
                ps=rem*(n-1+(1+n)*u)**k/n**2
            pt=prod**2*(1+u*(n+u)/(n+1))**k/n**2
            for j in range(3):assert rs[j]==ps[j] and rt[j]==pt[j]
        a,b,opp,same=sums[k]
        a+=r**2*rs[0]-r*(rs[1]+rt[1])
        b+=rs[2]-rt[2]
        opp+=r*rs[0]
        same+=r*rt[0]
        t=Q(1,n*(n+1))
        assert a==H4-4*H31+(2**k-1-k)+k*t
        assert b==comb(k,2)*(1-r*r-Q(1,(n+1)**2))-k*(r+2*prev)*t
        assert opp==H3+2**k-1 and same==H3
        sums[k]=[a,b,opp,same]
        if n in (1,2,10,400,N):
            print("n",n,"k",k,"A B opposite same g4",*[dec(x) for x in [a,b,opp,same,opp+same]])
    if n<=64:prod*=1+u/n
# Exact triangle vs square identity proves the sign of the universal truncation.
def gap(n):
    return sum((prefix[n]-prefix[n-i])/i**2 for i in range(1,n+1))
assert H4-4*H31==gap(N)>0
assert H4-4*H31<=Q(4,N//2)
print("triangle leftover",dec(H4-4*H31))
# Forward all-plus: in units 8 pi G=M=1, subtraction adds
# s^4/(1+s)+s^4/(1-s) to the zero forward bosonic h.
assert (1-u)*u**4+(1+u)*u**4==2*u**4
for k,name in enumerate(('super','heterotic','bosonic')):
    x=comb(k,2)
    hat=x
    a,b,opp,same=sums[k]
    # certify the ordering for the exact limits using lower and upper
    # rational integral-test bounds on zeta(3)
    lo,hi=H3+Q(1,2*(N+1)**2),H3+Q(1,2*N**2)
    assert x < lo+2**k-1 and hi+2**k-1 < 2*lo+2**k-1-hat
    print(name,"X",x,"|ghat4|",hat,"margin endpoints",dec(2*lo+2**k-1-hat-x),dec(2*hi+2**k-1-hat-x))
    print("prefix sha256(A|B|opp|same LF)",digest(sums[k]))
print("PASS all prefixes through",N,"and two polynomial residue checks for each k through 64")
