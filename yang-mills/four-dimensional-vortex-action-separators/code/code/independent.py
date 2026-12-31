"""Remote only. Reconstruct in physical matrix rows over Z[zeta_(2n)].
No imports, sine tables, moments or data summaries from the authors' programs.
"""
import json, math, itertools
from fractions import Fraction
from flint import fmpz_poly, arb as R, ctx
ctx.prec=384
ctx.threads=1
pi=R.pi()
SCALE=10**15
def show(*items):
    print(*(t.str(22) if isinstance(t,R) else t for t in items))
def real(t):
    return R(t.numerator)/t.denominator
def load(path):
    with open('data/'+path+'.json') as f: return json.load(f,parse_float=Fraction)
def matrix_products(block,n,M):
    # Kronecker encoding of k,l,v powers, zero guard against carry
    pitch=4*M+1
    h=n-2  # z^2=h*z-1 for z=exp(i*pi/n)
    roots=[(1,0)]
    for j in range(2*n):
        a,b=roots[-1]
        roots.append((-b,a+b*h))
    assert roots.pop()==(1,0)
    def packed(A,row,col):
        # col=None sums across columns since l gives the column uniquely
        p=[0]*(3*pitch*pitch); q=p.copy()
        for (k,l,d),v in A.items():
            if col is not None and (row-l)%n!=col: continue
            a,b=roots[(k*(2*row-l))%(2*n)]
            index=(d*pitch+l+M)*pitch+k+M
            p[index]=v*a; q[index]=v*b
        return fmpz_poly(p),fmpz_poly(q)
    def mult(p,q,r,s):
        u=p*r; w=q*s
        return u-w, (p+q)*(r+s)-u+(h-1)*w
    def product(i,j):
        # Row zero of A B. Other rows differ by exp(2*pi*i*k*row/n).
        x=y=fmpz_poly([])
        for mid in range(n):
            a,b=mult(*packed(block[i],0,mid),*packed(block[j],mid,None))
            x=x+a; y=y+b
        return x,y
    def extract(i,j):
        x,y=product(i,j)
        if i!=j:
            u,v=product(j,i)
            x=x-u; y=y-v
        out={}
        for idx in range(max(len(x),len(y))):
            a,b=int(x[idx]),int(y[idx])
            if not (a or b): continue
            d,l=divmod(idx//pitch,pitch)
            k=idx%pitch-2*M; l-=2*M
            c,e=roots[k*l%(2*n)] # undo row-zero phase
            u=a*c-b*e; v=a*e+b*c+h*b*e
            if i==j:
                assert v==0
                out[k,l,d]=u
            else:
                assert 2*u+h*v==0 and (h==0 or v%2==0)
                out[k,l,d]=v//(1+h) # times i (n=2) or i sqrt(3) (n=3)
        return out
    return extract

def radial_data(nodes,n,M,scale,sign):
    assert len(nodes)==(2*M+1)**2
    v={}
    for i,t in enumerate(nodes):
        if not t: continue
        assert t==sign*nodes[-1-i] and int(t*scale)==t*scale
        k,l=divmod(i,2*M+1); k-=M; l-=M
        assert k%n or l%n
        v[k,l]=int(t*scale)
    return v
def interpolate(nodes,special):
    out={}
    for k,l in set().union(*nodes):
        a,b,c=(v.get((k,l),0) for v in nodes)
        slope=0 if special else 4*(b-a)-(c-a)
        for i,t in enumerate((a,slope,c-a-slope)):
            if t: out[k,l,i]=t
    return out
def zeroth(A):
    return {u:v for u,v in A.items() if u[2]==0}
def diff(A,i):
    return {j:t*j[i] for j,t in A.items() if j[i]}
def rv(A):
    return {(k,l,d-1):v*d for (k,l,d),v in A.items() if d}
def norm(A):
    return R(sum(map(abs,A.values())))/SCALE
def coeffs(A,B=None):
    if B is None: B=A
    vals=[0]*9
    for (k,l,d),x in A.items():
        for j in range(5): vals[d+j]+=x*B.get((k,l,j),0)
    return vals
def moments(left,right):
    # Change variable back to the physical radius and integrate its
    # Laurent polynomial term by term, with exact rational endpoints.
    width=right-left
    def m(i,shift):
        value=R(0)
        for j in range(i+1):
            t=j+shift+1
            if t==0:
                if left==0: continue # unused constant
                val=real(right/left).log()
            else: val=real((right**t-left**t)/t)
            value+=real(math.comb(i,j)*(-left)**(i-j)/width**i)*val
        return value
    return [[m(i,s) for i in range(9)] for s in (-1,1)]
def profile(tag,n):
    print('MATRIX',tag,n)
    f=load(tag+str(n)); core=load(tag+'core'+str(n))
    radius=f['r']; J=len(radius)-1
    assert f['n']==n and radius[0]==0 and all(x<y for x,y in zip(radius,radius[1:]))
    assert radius[-1]==n*(Fraction(6,5) if tag=='su' else Fraction(1,2))
    assert Fraction(3,100)<radius[1]<Fraction(1,10) and core['B']<=28
    fields=[]
    for j in range(3):
        sign=1 if j==0 else -1
        vals=[radial_data(core['a'][j],n,core['B'],1,sign)]
        vals.extend(radial_data(a,n,f['K'],SCALE,sign) for a in f['p'][j][1:])
        assert len(vals)==2*J+1 and not vals[-1]
        fields.append(vals)
    total=R(0); integrated=[R(0),R(0)]; cap=R(0)
    freq=2*pi/n; root=R(1 if n==2 else 3).sqrt()
    for j in range(J):
        H,X,Y=block=[interpolate(a[2*j:2*j+3],j==i==0) for i,a in enumerate(fields)]
        get=matrix_products(block,n,core['B'] if j==0 else f['K'])
        W,U=moments(*radius[j:j+2])
        step=real(radius[j+1]-radius[j])
        def integral(a,w,b=None):
            poly=coeffs(a,b)
            if not j and w is W: assert not poly[0]
            return sum(c*y for c,y in zip(poly,w))
        def cov(D,C,w,sgn):
            if w is W and not j:
                residual=sum(abs(freq*D.get(k,0)*SCALE+sgn*root*C.get(k,0))
                             for k in zeroth(D).keys()|zeroth(C).keys())/SCALE**2
                show('D residual',residual)
                assert residual<R('1e-11')
                D={k:v for k,v in D.items() if k[2]}
                C={k:v for k,v in C.items() if k[2]}
            return (freq**2*integral(D,w)+2*freq*sgn*root*integral(D,w,C)/SCALE
                    +root**2*integral(C,w)/SCALE**2)/SCALE**2
        if not j:
            assert all(norm(t)<12 for t in block)
            assert all(norm(zeroth(t))<b for t,b in zip(block,[2,5,5]))
            hh=zeroth(get(0,0))
            for u,t in zeroth(H).items(): hh[u]=n*n*hh.get(u,0)+(2*n-n*n)*SCALE*t
            for u in list(hh):
                if u not in H: hh[u]*=n*n
            hh[0,0,0]=hh.get((0,0,0),0)+(1-n)*SCALE**2
            error=norm(hh)/(n*n*SCALE)
            assert error<R('1e-12')
            show('projector residual',error)
        energy=sum(integral(rv(t),w) for t,w in zip(block,(W,U,U)))/(SCALE*step)**2
        for i,t in enumerate([X,Y]):
            energy+=cov(diff(H,i),get(i+1,0),W,-1)
            integrated[i]+=2*pi*integral(t,U)/SCALE**2
        curl=diff(X,1)
        for k,t in diff(Y,0).items(): curl[k]=curl.get(k,0)-t
        total+=pi*(energy+cov(curl,get(1,2),U,1))
        v=coeffs(H)
        for i in range(5):
            bound=sum(R(math.comb(i,k))*v[k]/math.comb(4,k) for k in range(i+1))/SCALE**2
            if bound.upper()>cap: cap=bound.upper()
    lim,a,b=({
        ('su',2):('9.87617','.250001','.290'),('su',3):('4.38754','.222223','.259'),
        ('short',2):('10.044','.250001','.263'),('short',3):('4.445','.222223','.240')
    })[tag,n]
    corrected=(total.sqrt()+R('1e-5'))**2
    show('model',total,'upper expression',corrected,'slack',R(lim)-corrected)
    show('Bernstein',cap,'X Y',*integrated)
    assert corrected<R(lim) and cap<R(a) and all(t<R(b) for t in integrated)
    if tag=='su': show('percent excess of decimal cap',100*(R(lim)*n*n/(4*pi**2)-1))
    print('PASS matrix',tag,n)
if __name__=='__main__':
    print('precision',ctx.prec)
    for n in [2,3]:
        for tag in ['su','short']: profile(tag,n)
