"""Six linearized Weyl insertions via square-free extraction, finite differences, fresh beams."""
from spin import *
from math import factorial
from fractions import Fraction
from random import Random
import json
from pathlib import Path
four=list(combinations(range(6),4))
def volumes(P):
    validate(P)
    V=list(map(mom,P))
    return [int(fmpz_mat([V[i] for i in subset]).det()) for subset in four]
# Möbius inversion on subsets extracts the multilinear part. In this convention
# I(S)=sum_{i<j} <ij>^4 and J(S)=sum_{i<j<l} (<ij><jl><li>)^2.
def invariant(V):
    n=len(V)
    W=[[wedge(x,y)**2 for y in V] for x in V]
    even=third=0
    for m in range(2,n+1):
        for S in combinations(range(n),m):
            sign=(-1)**(n-m)
            if n%2==0:
                even+=sign*sum(W[i][j]**2 for i,j in combinations(S,2))**(n//2)
            if n%3==0:
                third+=sign*sum(W[i][j]*W[j][k]*W[k][i] for i,j,k in combinations(S,3))**(n//3)
    require(even%factorial(n//2)==third%factorial(n//3)==0)
    return even//factorial(n//2),third//factorial(n//3)
def bare(P,h):
    L=[p[0] for p,s in zip(P,h) if s==1]
    R=[p[1] for p,s in zip(P,h) if s==-1]
    a,b=invariant(L); c,d=invariant(R)
    return [
        a*(len(L)==6),b*(len(L)==6),a*c*(len(L)==4),b*d*(len(L)==3),
        a*c*(len(L)==2),c*(len(R)==6),d*(len(R)==6)]
def poly(samples):
    # Newton forward differences in the falling factorial basis.
    out=[0]*len(samples)
    basis=[1]
    for i in range(len(samples)):
        a=Fraction(samples[0],factorial(i))
        require(a.denominator==1,a)
        for j,c in enumerate(basis): out[j]+=c*a.numerator
        samples=[v-u for u,v in zip(samples,samples[1:])]
        basis=[p-i*q for p,q in zip([0]+basis,basis+[0])]
    return out
def rows(S,h,z=0):
    F=[]; A=[]
    for k in range(20-shift(h)):
        P=shell(S,k,z)
        F.append(prod(volumes(P)))
        A.append(bare(P,h))
    f=poly(F)
    require(not any(f[15:]),f)
    q=[poly(list(t)) for t in zip(*A)]
    require(all(not any(t[5-shift(h):]) for t in q),q)
    out=[poly([x*y for x,y in zip(F,t)]) for t in zip(*A)]
    require(all(t[-1]==0 for t in out))
    return [list(t) for t in zip(*out)],f[14],[t[4-shift(h)] for t in q]
S0=[((1,1),(1,1)),((2,-1),(2,-1)),((1,3),(1,3)),((1,2),(-2,1))]
P=shell(S0,2)
print('six conserved null vectors',list(map(mom,P)))
V=volumes(P)
require(V==[-1536,1758,-222,3024,-4560,4782,966,570,-792,-3990,-1176,-360,582,4200,-210],V)
require(bare(P,[1]*6)[:2]==[2116520,344596])
print('all volumes',V,'product',prod(V),'chiral',bare(P,[1]*6)[:2])
for Q in permutations(P): require(prod(volumes(Q))==prod(V))
U=shell(S0[:3]+[((1,2),(1,2))],5)
for pair in combinations(range(6),2):
    Q=iter(U[2:])
    test=[U[pair.index(i)] if i in pair else next(Q) for i in range(6)]
    require(prod(volumes(test))==0,pair)
print('720 relabelings, 15 hard-pair stationary zeros')
fixed=json.loads(Path('evidence/fixed.json').read_text())
raw=[]; dressed=[]
for z,h,top in fixed['keys']:
    M,f,a=rows(S0,h,z)
    require(top==f!=0 and M[-2]==[f*x for x in a],f)
    raw.append(a); dressed.append(M[-2])
    print('fixed',z,h,'F14',f,'A4',a)
for typ,m in [('stripped',raw),('weighted',dressed)]:
    det=int(fmpz_mat(m).det())
    require(fixed[typ]['matrix']==m and det==fixed[typ]['det']!=0,typ)
    print(typ,'rank',rank(m),'det',det)
def axis(leg,h):
    l,t=leg
    return tuple(l) if h==1 else (t[1],-t[0])
def background(kind,S,h):
    require(len(S)==4 and len(h)==6)
    u=[axis(b,c) for b,c in zip(S,h[2:])]
    if kind in ('stationary','pp','wave'): require(all(x==y for x,y in S[:4 if kind=='stationary' else 3]))
    if kind in ('wave','plane2'): require(all(t==[-l[1],l[0]] for l,t in S[3 if kind=='wave' else 0:]))
    if kind=='plane2': require(S[0]==S[1] and S[2]==S[3])
    if kind in ('one','pp31','pp22'):
        size={'one':4,'pp31':3,'pp22':2}[kind]
        require(len(set(u[:size]))==1 and len(set(u[size:]))<=1)
        if size!=4: require(wedge(u[0],u[-1])!=0)
count=0
for name,item in json.loads(Path('evidence/crossing.json').read_text()).items():
    if name=='example': continue
    for mode in ('bare','finite','excess','leading'):
        m=item[mode]; matrix(m)
        for key,row in zip(m['keys'],m['matrix']):
            S,h=key[:2]; background(name,S,h)
            if mode in ('excess','leading'):
                d=key[2] if mode=='excess' else 18
                require(6<=d<=18)
                r=rows(S,h)[0][d-shift(h)]
            else:
                p=shell(S,3); v=prod(volumes(p))
                r=[x*(1 if mode=='bare' else v) for x in bare(p,h)]
            require(row==[r[j] for j in m['columns']],name,mode,row)
            count+=1
    print(name,[len(item[t]['matrix']) for t in ['bare','finite','excess','leading']])
require(count==134,count)
print('PASS',count,'six-leg rows')
# Fresh linear pp modes. Real beam axes in the convention of the displayed D.
rng=Random(60348)
def free():
    return (rng.randint(2,9),rng.randint(-9,-2))
for size,goal in [(2,[7,7,5]),(3,[2,2,2]),(4,[0,0,0])]:
    finite=[]; high=[]; top=[]; sub=[]
    axes=[(2,3)]*size+[(3,-2)]*(4-size)
    for h in product([-1,1],repeat=6):
        S=[(a,free()) if s==1 else (free(),(-a[1],a[0])) for a,s in zip(axes,h[2:])]
        for k in (4,7):
            p=shell(S,k,-2)
            finite.append([x*prod(volumes(p)) for x in bare(p,h)])
        M,_,_=rows(S,h,-2)
        high+=M[6-shift(h):-1]; top.append(M[-2]); sub.append(M[-4])
        if size==2: require(M[-2][0]==2*M[-2][1] and M[-2][5]==2*M[-2][6])
    values=list(map(rank,[finite,high,top]))
    print('fresh pp split',size,4-size,values,'rank(18+16)',rank(top+sub))
    require(values==goal and rank(top+sub)==goal[0])
print('PASS fresh beams')
