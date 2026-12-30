"""Fresh two-column enclosure using the uniform Gram disk, no submitted vectors."""
from axis import emit,signs
from math import factorial,lcm
from fractions import Fraction as Q
from functools import lru_cache
import hashlib
# Energy units 10^-7. H is the true scaled Hamiltonian at N=2.
L0,U0,L1,U1=21107032,21107036,33548491,33548535
unit=10**7
w=Q(74,100)
room=Q(16,100)
L=Q(L1,unit)
assert L+room<Q(35157,10000)
den=lcm(4*w.denominator,(1/(32*w*w)).denominator,unit)
def integer(x):
    y=x*den
    assert y.denominator==1
    return int(y)
def basis(k,h):
    return [(s-k-2*j,j) for s in range(k,h+1) for j in range((s-k)//2+1)]
def image(k,i,j):
    # J on s^i t^j z^k, z = M11 - M22 + 2i M12, t = |z|^2
    a=i+2*j+k
    terms={(i,j):integer(w*(3+2*a)-L),(i+1,j):integer(-w/4),
           (i+2,j):integer(1/(32*w*w)),(i,j+1):integer(-1/(32*w*w))}
    if i:terms[i-1,j]=integer(-4*w*i*(i+2+4*j+2*k))
    if j:terms[i+1,j-1]=integer(-16*w*j*(j+k))
    return terms
@lru_cache(None)
def moment(i,j):
    h=i+2*j
    val,rem=divmod(2**h*factorial(h+2),2*(j+1))
    assert not rem
    return val
def search(matrix,count):
    # Scaled integer LDL proposals. No rounding enters the final test.
    D=1<<560
    r=[[v*D for v in row[:i+1]] for i,row in enumerate(matrix)]
    vectors=[]
    for i,row in enumerate(r):
        if row[i]<0:
            x=[0]*len(r);x[i]=D
            for j in range(i-1,-1,-1):
                x[j]=-sum(x[a]*r[a][j] for a in range(j+1,i+1))//r[j][j]
            shift=max(map(abs,x)).bit_length()-320
            vectors.append([v>>shift for v in x])
            if len(vectors)==count:return vectors
        for line in r[i+1:]:
            mult=line[i]*D//row[i]
            for j in range(i+1,len(line)):line[j]-=mult*r[j][i]//D
    raise ValueError(('too few',len(vectors),count,len(r)))
def check(k,order,fp):
    basis1=basis(k,order);m=len(basis1);r=len(basis(k,2));d=r-int(k==0)
    p=[{key:1} for key in basis1]
    y=[image(k,*key) for key in basis1]
    def dot(f,g):
        return sum(a*b*moment(i+u,j+v+k) for (i,j),a in f.items() for (u,v),b in g.items())
    G=[[dot(v,z) for z in p[:r]] for v in p[:r]]
    H=[[dot(v,z) for z in p] for v in y]
    M=[[dot(v,z) for z in y] for v in y]
    assert H==list(map(list,zip(*H)))
    block=[g+[h[i] for h in H] for i,g in enumerate(G)]
    block+=[h[:r]+[b-integer(room)*a for a,b in zip(h,f)] for h,f in zip(H,M)]
    # Include the Gram coordinates as additional unknowns in the search.
    V=[v[r:] for v in search(block,d)]
    def combine(x,polys):
        z={}
        for c,g in zip(x,polys):
            if c:
                for t,v in g.items():z[t]=z.get(t,0)+c*v
        return z
    a=[combine(v,p) for v in V];b=[combine(v,y) for v in V]
    data=[g+[dot(t,p[i]) for t in b] for i,g in enumerate(G)]
    data+=[[dot(t,v) for v in p[:r]]+[dot(t,z)-integer(room)*dot(f,z) for z in b] for f,t in zip(a,b)]
    emit(data,r,fp)
    print('disk',k,order,m,d,flush=True)
    for endpoint in [[U0,L0],[U1],[]][k]:
        shift=integer(L-Q(endpoint,unit))
        if endpoint==L0:
            mat=[[x+shift*c for x,c in zip(line,h)] for line,h in zip(M,H)]
        else:
            mat=[[z+shift*dot(p[i],v) for z,v in zip(h,p)] for i,h in enumerate(H)]
        vec=search(mat,1)[0]
        u=combine(vec,p);t=combine(vec,y)
        val=dot(t,t)+shift*dot(u,t) if endpoint==L0 else dot(u,t)+shift*dot(u,u)
        emit([[val]],0,fp)
        print('disk test',endpoint,'negative',flush=True)
if __name__=='__main__':
    with open('disk','w') as f:
        for i,s in enumerate([28,42,16]):check(i,s,f)
    print('disk gap',L1-U0,U1-L0,unit,hashlib.sha256(open('disk','rb').read()).hexdigest())
