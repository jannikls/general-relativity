"""Five-point sharpness and deliberate degeneracies. All calculations over Z."""
from itertools import permutations,combinations
from math import prod
from random import Random

def check(val):
    if not val: raise ArithmeticError('failed control')
def bracket(a,b):
    return a[0]*b[1]-b[0]*a[1]
def vecsum(x,y,k=1):
    return tuple(i+k*j for i,j in zip(x,y))
def components(x,y):
    return tuple(a*b for a in x for b in y)
def signed(perm):
    return (-1)**sum(a>b for a,b in combinations(perm,2))
perms=list(permutations(range(4)))
pairs=list(combinations(range(5),2))
def polys(L,R):
    p=[components(*t) for t in zip(L,R)]
    check(not any(map(sum,zip(*p))))
    A=lambda i,j:bracket(L[i],L[j])
    B=lambda i,j:bracket(R[i],R[j])
    check(A(0,1)*A(2,3)-A(0,2)*A(1,3)+A(0,3)*A(1,2)==0)
    check(all(sum(A(a,j)*B(j,b) for j in range(5))==0 for a,b in pairs))
    P=prod(A(i,j) for i,j in pairs)
    E=sum(signed(q)*prod(p[i][q[i]] for i in range(4)) for q in perms)
    H=sum((A(i,j)*B(i,j))**2 for i,j in pairs)
    # Fourth invariant of a binary quintic, dressed to weights +4,+4,+4,+4,-4.
    mixed=prod(B(i,4) for i in range(4))*sum(
        (A(a,b)*A(c,d))**4*A(a,c)*A(b,d) for a,b,c,d in perms)
    return P,E,H,mixed

def ray(L,R,i,j,z,slope=1):
    a=vecsum(L[i],L[j],-slope);b=vecsum(R[j],R[i],slope)
    x=L[:];y=R[:]
    for k in (i,j):
        x[k]=vecsum(L[k],a,slope*z if k==i else z)
        y[k]=vecsum(R[k],b,slope*z if k==j else -z)
    return x,y
def degree(v):
    res=-1;i=0
    while v:
        if v[0]:res=i
        v=[y-x for x,y in zip(v,v[1:])]
        i+=1
    return res
rng=Random(550009)
def sample():
    def V():return tuple(rng.randint(-23,23) for _ in range(2))
    L=[V() for _ in range(3)]+[(1,0),(0,1)];R=[V() for _ in range(3)]
    R.extend(tuple(-sum(L[i][a]*R[i][b] for i in range(3)) for b in (0,1)) for a in (0,1))
    return L,R
generic=0
for trial in range(3):
    L,R=sample()
    P,E,H,mix=polys(L,R)
    check(P*E*H*mix!=0)
    for i,j in pairs:
        trans=list(range(5));trans[i],trans[j]=j,i
        A,B,C,D=polys([L[s] for s in trans],[R[s] for s in trans])
        check((A,B,C)==(-P,-E,H) and (j==4 or D==mix))
        seq=[polys(*ray(L,R,i,j,z)) for z in range(151)]
        pp,ee,hh,mm=map(list,zip(*seq))
        sig=(degree(pp),degree(ee),degree(hh))
        q=vecsum(L[i],L[j],-1)
        if sig!=(6,2,4):
            print("exceptional ray",trial,i,j,sig,"soft angles",[(r,bracket(q,L[r])) for r in range(5) if r not in (i,j)],"hard brackets",bracket(L[i],L[j]),bracket(R[i],R[j]))
            alt=[polys(*ray(L,R,i,j,z,2)) for z in range(25)]
            print("point",L,R)
            print("retargeted slope=2, base PE and mixed raw degrees",degree([a*b for a,b,c,d in alt]),degree([d for a,b,c,d in alt]))
            check(degree([a*b for a,b,c,d in alt])==8)
        else:generic+=1
        check(all(0<=a<=b for a,b in zip(sig,(6,2,4))))
        for z in range(9):
            X,Y=ray(L,R,i,j,z)
            check(pp[z]+polys([X[s] for s in trans],[Y[s] for s in trans])[0]==0)
        for power in (0,1,7,31):
            a=degree([p*e*w**power for p,e,w,_ in seq])
            b=degree([v*w**power for p,e,w,v in seq])
            check(a==sig[0]+sig[1]+sig[2]*power)
            if j==4:check(8<=b<=2*(8+4*power))
            elif sig==(6,2,4):check(b%4==0)
            else:check(0<=b<=12+4*power)
            print('trial,pair,Hpower,raw_PEH,raw_mixed',trial,i,j,power,a,b)
# Dotted hard bracket zero, nonzero angle bracket. Force the two hard dotted
# spinors proportional by solving conservation on two soft spectators.
L=[(1,1),(2,5),(3,7),(1,0),(0,1)]
R=[(1,2),(3,6),(-2,3)]
R.extend(tuple(-sum(L[i][a]*R[i][b] for i in range(3)) for b in (0,1)) for a in (0,1))
check(bracket(R[0],R[1])==0 and bracket(L[0],L[1])!=0)
print('null sum P,E,H,mixed',*polys(L,R))
# Full U-rank loss at m=4: choose lambda_i=(1,0), arbitrary spanning dots summing to zero.
R=[(1,0),(0,1),(1,2),(-2,-3)]
check(all(bracket(R[i],R[j]) for i,j in combinations(range(4),2)))
check(not any(map(sum,zip(*R))))
print('rank-one U at four legs with all six dotted minors nonzero')
check(generic>=24)
print('generic patterns',generic,'of 30')
print('OK')
