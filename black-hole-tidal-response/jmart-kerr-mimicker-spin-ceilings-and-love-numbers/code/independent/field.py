"""Second calculation using only the JSON input.
Sparse multivariate ring in (dr,dc,e) with e^2=0 and d_phi e=im e.
A fourth key carries prime parities for the exact radical run.
Numerical runs instead embed the radicals directly into Acb.
"""
import json, sys, itertools as it, math
from pathlib import Path
from flint import fmpq as Q, fmpq_mat, ctx, acb, arb
if not __debug__: raise SystemExit("use checks enabled")
ctx.threads=1
D=Path('lift/data')
data=lambda name:json.loads((D/(name+'.json')).read_text())
models=data('systems')
r3=range(3); r6=range(6); r8=range(8)
def sub(n):return it.combinations(r6,n)
def rows(n,m,f):return [[f(i,j) for j in range(m)] for i in range(n)]
def transpose(a):return list(zip(*a))
def dot(a,b):return sum((x*y for x,y in zip(a,b)),zero)
def mm(a,b):return [[dot(row,col) for col in transpose(b)] for row in a]
def apply(a,b):return [dot(row,b) for row in a]
def minus(a,b):return [[v-w for v,w in zip(x,y)] for x,y in zip(a,b)]
def decompose(a):
    s=1; u=abs(a); square=1; i=2
    while i*i<=u:
        while u%(i*i)==0: u//=i*i;square*=i
        if u%i==0: u//=i;s*=i
        i+=1
    return square,s*u*(-1 if a<0 else 1)
def atom(x=1,k=1,i=0,j=0,w=0):
    a=Q(x)
    if not a:return P({})
    if bits:
        a=acb(a)*(acb(k).sqrt() if k!=1 else 1); k=1
    return P({(i,j,w,k):a})
def root(q):
    q=Q(q);u,k=decompose(int(q.p*q.q))
    return atom(Q(u,q.q),k)
def wrap(x):return x if isinstance(x,P) else atom(x)
class P:
    __slots__=('c',)
    def __init__(self,c):self.c=c
    def __add__(a,b):
        b=wrap(b)
        if not b.c:return a
        if not a.c:return b
        z=a.c.copy()
        for k,v in b.c.items():z[k]=z.get(k,0)+v
        return P({k:v for k,v in z.items() if (not v.is_zero() if bits else v!=0)})
    __radd__=__add__
    def __neg__(a):return P({k:-v for k,v in a.c.items()})
    def __sub__(a,b):return a+-wrap(b)
    def __rsub__(a,b):return wrap(b)+-a
    def __mul__(a,b):
        b=wrap(b)
        if not a.c or not b.c:return zero
        z={}
        for (i,j,w,k),v in a.c.items():
            for (p,q,t,l),u in b.c.items():
                if w+t>1 or i+j+p+q>order:continue
                g=math.gcd(k,l); h=i+p,j+q,w+t,(k//g)*(l//g)
                val=v*u
                if g!=1:val*=g
                if k<0 and l<0:val=-val
                z[h]=z.get(h,0)+val
        return P({k:v for k,v in z.items() if (not v.is_zero() if bits else v!=0)})
    __rmul__=__mul__
    def __pow__(a,n):
        if n<0:return a.recip()**(-n)
        if n==0:return one
        if n==1:return a
        y=a**(n//2)
        return y*y*(a if n%2 else one)
    def recip(a):
        u=a.c[0,0,0,1]
        if bits:assert not u.contains(0)
        else:assert all(i+j+w or k==1 for i,j,w,k in a.c)
        # Exact finite geometric expansion in the augmentation ideal.
        b=P({(0,0,0,1):1/u})
        h=-b*P({k:t for k,t in a.c.items() if any(k[:3])})
        ans=b
        for _ in range(order+1):ans=b+h*ans
        return ans
    def __truediv__(a,b):return a*wrap(b).recip()
    def __rtruediv__(a,b):return wrap(b)*a.recip()
    def diff(a,i):
        if i<3:return zero
        if i==5:return P({k:v for k,v in a.c.items() if k[2]})*im
        return P({(p-(i==3),q-(i==4),w,k):v*(p if i==3 else q)
                  for (p,q,w,k),v in a.c.items() if (p if i==3 else q)})
    def trim(a,n):return P({k:v for k,v in a.c.items() if k[0]+k[1]<=n})
    def test(a):return all(v.contains(0) for v in a.trim(0).c.values()) if bits else not a.trim(0).c
    def val(a,w):return a.c.get((0,0,w,1),acb(0))
def cross(a,b):return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in r3]
def cof(A):return [cross(A[i-2],A[i-1]) for i in r3]
def det(A):return dot(A[0],cross(A[1],A[2]))
def inverse(A):
    scale=det(A).recip()
    return [[v*scale for v in row] for row in transpose(cof(A))]
def solve(m):
    s=models[str(m)]
    tab=fmpq_mat([[Q(a) for a in row+y] for row,y in zip(s['A'],s['rhs'])])
    red,r=tab.rref()
    assert r==len(s['A'][0]) and all(red[i,i]==1 for i in range(r))
    return [[red[i,r+j] for i in range(r)] for j in range(2)]
def perm_sign(indices):
    return (-1)**sum(a>b for a,b in it.combinations(indices,2))
def tensor3(T,i,j,k):
    if i==j or j==k or i==k:return zero
    return T[tuple(sorted([i,j,k]))]*perm_sign((i,j,k))
def fields(m,column,x0,c0,branch,corrupt):
    global order
    x=atom(x0)+atom(i=1); c=atom(c0)+atom(j=1)
    s=models[str(m)]
    scale=[root(Q(u)*(39 if column else 1)) for u in s['scales']]
    weights=[w*q for w,q in zip(scale,solve(m)[column])]
    u=1-c*c; d=x*x-1; f=d+4*u
    # Generalised binomial series about c0
    u0=1-Q(c0)**2
    e=atom(w=1)
    if m==1:
        t=u/u0-1
        e=e*root(u0)*(1+t/2-t*t/8+t**3/16)
    else:e=e*u
    radial=((x-1)/(x+1))**m
    factors={1:e*radial,-1:e/radial}
    def read(tab,count):
        out=[zero]*count
        for b,i,r,l,val in tab:
            if branch and b<0:continue
            out[i]+=Q(val)*factors[b]*x**r*c**l
        return out
    # Seed coordinate perturbations from the signed polynomial basis.
    spin=data('seed_'+('m1' if m==1 else '')+'s2')
    h1,h2=(read(spin[k],8) for k in ('up','um'))
    dh=[weights[0]*aa+weights[1]*bb for aa,bb in zip(h1,h2)]
    if corrupt:dh[3]+=e*x/10000
    U=x+2*c+dh[0]; V=x-2*c+dh[1]
    a=1-6/(U+3); b=1+2/(V-1)
    rad=(a+b)/2
    h=[[f/d+dh[2]/d**2,dh[3]/(u*d),I*dh[4]/d],
       [dh[3]/(u*d),f/u+dh[5]/u**2,I*dh[6]/u],
       [I*dh[4]/d,I*dh[6]/u,d*u+dh[7]]]
    G=[[-one,zero,zero],[zero,one,zero],[zero,zero,rad]]
    B=rows(3,3,lambda i,j:zero)
    psi=[zero]*5+[(a-b)/2]
    for ch in range(4):
        name='seed_'+('m1s1' if m==1 else '')+str(ch)
        for label,table in data(name).items():
            wt=weights[2+2*ch+(label[0]=='b')+14*label.endswith('1')]/((U+3)*(V-1))
            p,q=read(table,2)
            A=G if ch<2 else B
            i=ch%2
            A[i][2]+=wt*p; A[2][i]+=(-1 if ch>=2 else 1)*wt*p
            psi[(3,4,0,1)[ch]]+=wt*q
    # Generalised metric by triangular B-transform; add dual coordinate.
    gi=inverse(G)
    base=rows(6,6,lambda i,j:gi[i][j] if i<3 and j<3 else G[i-3][j-3] if min(i,j)>=3 else zero)
    sh=rows(6,6,lambda i,j:B[i-3][j] if i>=3 and j<3 else atom(i==j))
    base=mm(mm(sh,base),transpose(sh))
    z=psi[3:]+psi[:3]
    b=apply(base,z)
    rep=[[base[i][j]-psi[i]*psi[j]/rad for j in r6]+[psi[i]/rad,b[i]] for i in r6]
    rep+=[[p/rad for p in psi]+[-1/rad,zero],b+[zero,dot(b,z)-rad]]
    if m==2:
        waves=(factors[1]*(x*x+4*x+5)-(factors[-1]*(x*x-4*x+5) if not branch else zero))
        a,b,c1,d1,e1,f1=[waves*v for v in weights[10:16]]
    else:
        a,b,c1,d1,e1,f1=[factors[1]*(weights[i]*(x+1)**2*c+weights[i+14]*(x+2)) for i in range(10,16)]
    # Lie-algebra generator in the prescribed ordering.
    K=[[a,-c1,0,0,-d1,0,0,0],[c1,-b,0,d1,0,0,0,0],[0,0,e1,0,0,0,f1,0],
       [0,-d1,0,-a,-c1,0,0,0],[d1,0,0,c1,b,0,0,0],[0,0,0,0,0,-e1,0,f1],
       [0,0,-f1,0,0,0,-e1,0],[0,0,0,0,0,-f1,0,e1]]
    transform=rows(8,8,lambda i,j:root(Q(s['d'][j])/Q(s['e'][i]))*Q(s['H'][i][j]))
    right=mm(rows(8,8,lambda i,j:atom(i==j)+K[i][j]),transform)
    Y=mm(transpose(transform),mm(rep,right))
    lapse=Y[6][6]
    dual=[-Y[i][6]/lapse for i in r6]
    flat=rows(6,6,lambda i,j:Y[i][j]+Y[i][6]*dual[j])
    gi=[r[:3] for r in flat[:3]]; internal=inverse(gi)
    bfield=mm([r[:3] for r in flat[3:]],internal)
    assert all((bfield[i][j]+bfield[j][i]).test() for i in r3 for j in r3)
    dil=lapse/det(gi)
    # Solve dualization using cofactors of h and exact linearized determinant.
    volume=f+(det(h)-f*f)/(2*f)
    flux=mm(flat,[[dual[(i+3)%6].diff(j+3) for j in r3] for i in r6])
    magnetic=[[(-lapse/volume)*v for v in row] for row in mm(flux,cof(h))]
    def F(a,i,j):return zero if i==j else magnetic[a][3-i-j]*(1 if (j-i)%3==1 else -1)
    # The static time connection fixes the azimuthal sign independently.
    omega=20*root(39)*(x-1)*u/f
    for i in [0,1]:
        delta=(F(0,i,2)-omega.diff(3+i)).trim(0)
        assert P({k:v for k,v in delta.c.items() if not k[2]}).test(),delta.c
    order=2
    # Integrate the static part of the curl on straight segments.
    gauge=[]
    for a in r3:
        vec=[zero]*3
        for i in [0,1]:
            q=F(a,i,2)
            vec[i]=P({k:v for k,v in q.c.items() if k[2]})*I/m
            vec[2]+=P({(p+(i==0),l+(i==1),0,k):v/(p+l+1)
                       for (p,l,w,k),v in q.c.items() if not w and p+l<2})
        gauge.append(vec)
    for a,i,j in it.product(r3,repeat=3):
        if i<j and not corrupt:
            gap=(gauge[a][j].diff(i+3)-gauge[a][i].diff(j+3)-F(a,i,j)).trim(0)
            assert gap.test(),(a,i,j,gap.c)
    h_inv=inverse(h)
    def frame(sign):return rows(6,6,lambda i,j:gauge[i][j-3]*sign if i<3 and j>=3 else atom(i==j))
    def block(g,k):return rows(6,6,lambda i,j:g[i][j] if max(i,j)<3 else k[i-3][j-3] if min(i,j)>=3 else zero)
    g=mm(transpose(frame(1)),mm(block(internal,[[-lapse*v for v in r] for r in h]),frame(1)))
    inv=mm(frame(-1),mm(block(gi,[[-v/lapse for v in r] for r in h_inv]),transpose(frame(-1))))
    assert all((v-(i==j)).test() for i,row in enumerate(mm(g,inv)) for j,v in enumerate(row))
    H={}
    for i,j,k in sub(3):
        if k<3:v=zero
        elif j<3:v=bfield[i][j].diff(k)
        elif i<3:
            v=F(i+3,j-3,k-3)-sum(bfield[i][a]*F(a,j-3,k-3) for a in r3)
        else:v=zero
        H[i,j,k]=v
    # Pull back the 3-form by elementary shears.
    for a,l in it.product(r3,r3):
        for t in sub(3):
            if l+3 in t and a not in t:
                w=tuple(a if i==l+3 else i for i in t)
                H[t]+=gauge[a][l]*tensor3(H,*w)
    return g,inv,H,dil
def equations(g,gi,H,dil):
    global order
    order=1
    # Curvature by differentiating the connection with an upper index.
    conn={}
    for i,j in it.combinations_with_replacement(r6,2):
        v=apply(gi,[(g[j][l].diff(i)+g[i][l].diff(j)-g[i][j].diff(l))/2 for l in r6])
        for k in r6:conn[k,i,j]=conn[k,j,i]=v[k]
    trace=[sum(conn[j,i,j] for j in r6) for i in r6]
    grad=[dil.diff(i)/dil/4 for i in r6]
    # Raise one slot at a time. Conserve e^-2Phi sqrt(-g) H^abc.
    T={(i,j,k):tensor3(H,i,j,k) for i,j,k in it.product(r6,repeat=3)}
    for ax in (2,1,0):
        tmp={}
        for i,j in it.product(r6,repeat=2):
            def at(k):return (i,j,k) if ax==2 else (i,k,j) if ax==1 else (k,i,j)
            for k,v in enumerate(apply(gi,[T[at(l)] for l in r6])):tmp[at(k)]=v
        T=tmp
        if ax==1:H2=T
    order=0
    ric={}; result={};scalar=zero
    for i,j in it.combinations_with_replacement(r6,2):
        R=sum(
              conn[k,i,j].diff(k)+trace[k]*conn[k,i,j]-
              dot([conn[k,i,l] for l in r6],[conn[l,j,k] for l in r6]) for k in r6)-trace[i].diff(j)
        hess=grad[i].diff(j)-sum(conn[k,i,j]*grad[k] for k in r6)
        Hsq=sum(tensor3(H,i,k,l)*H2[j,k,l] for k,l in it.product(r6,repeat=2))
        ric[i,j]=R
        result[f'R{i}{j}']=R+2*hess-Hsq/4
        scalar+=gi[i][j]*(R+4*hess-4*grad[i]*grad[j])*(2 if i!=j else 1)
    result['D']=scalar-sum(T[idx]*v for idx,v in H.items())/2
    for i,j in sub(2):
        result[f'H{i}{j}']=sum(T[k,i,j].diff(k)+(trace[k]-2*grad[k])*T[k,i,j] for k in r6)
    for indices in sub(4):
        result['C'+''.join(map(str,indices))]=sum((-1)**j*H[indices[:j]+indices[j+1:]].diff(i) for j,i in enumerate(indices))
    assert len(result)==52
    return result,ric
def adapted(g,res):
    # Work in the original index order. Change basis by horizontal lifts
    # and the dual coframe. A contravariant 2-form transforms dually.
    det2=g[1][1]*g[2][2]-g[1][2]**2
    adj=[[g[2][2],-g[1][2]],[-g[1][2],g[1][1]]]
    e=rows(6,6,lambda i,j:atom(i==j))
    f=rows(6,6,lambda i,j:atom(i==j))
    for j in (0,3,4,5):
        h=apply(adj,[g[1][j],g[2][j]])
        for i,k in enumerate((1,2)):
            f[k][j]=h[i]/det2
            e[j][k]=-f[k][j]
    out={'D':res['D']}
    R=rows(6,6,lambda i,j:res[f'R{min(i,j)}{max(i,j)}'])
    r=mm(mm(e,R),transpose(e))
    for i,j in it.combinations_with_replacement(r6,2):out[f'R{i}{j}']=r[i][j]
    for prefix,n,mat in [('H',2,f),('C',4,e)]:
        for idx in sub(n):
            total=zero
            for src in it.product(*[[k for k in r6 if mat[j][k].c] for j in idx]):
                if len(set(src))!=n:continue
                total+=res[prefix+''.join(map(str,sorted(src)))]*perm_sign(src)*math.prod(mat[j][k] for j,k in zip(idx,src))
            out[prefix+''.join(map(str,idx))]=total
    assert len(out)==52
    return out
def case(m,col,x,c,branch=1,bad=False):
    global order,im,zero,one,I
    order=3
    zero=P({});one=atom();I=atom(k=-1);im=I*m
    print('case',bits,m,'EB'[col],x,c,'branch',branch,'corrupt',bad,flush=True)
    F=fields(m,col,x,c,branch,bad)
    R,Ric=equations(*F)
    red=adapted(F[0],R)
    rejected=sum(not p.test() for p in red.values())
    assert bool(rejected)==bad
    print('adapted 52 excluded',rejected)
    missed=[k for k,p in R.items() if not p.test()]
    if missed:print('excluded',missed,flush=True)
    assert bool(missed)==bad
    if bits:
        bg=max(abs(p.val(0)).upper() for p in R.values())
        lin=max(abs(p.val(1)).upper() for p in R.values())
        norm=max(abs(p.val(1)).lower() for p in Ric.values())
        print('maxima',bg.str(10),lin.str(10),'relative',(lin/norm).str(10),'positive scale',norm.str(10))
        if not bad:assert norm>0 and lin/norm < arb(2)**(90-bits) and lin>0
    else:
        print('zero pairs',sum(p.test() for p in R.values()),'of 52')
    print(' '.join(k+'='+('0' if not bits else abs(p.val(1)).upper().str(4)) for k,p in R.items()) if not bad else 'mutation detected')
if __name__=='__main__':
    for bits in map(int,sys.argv[1:]):
        ctx.prec=bits or 256
        for m,col in it.product((2,1),(0,1)):
            case(m,col,'7/3','1/5')
            if bits and m==2:
                case(m,col,'23/5','-3/7')
                case(m,col,'13/2','2/9',0)
            case(m,col,'31/8','-2/5')
        case(1,0,'7/3','1/5',bad=True)
    print('COMPLETE')
