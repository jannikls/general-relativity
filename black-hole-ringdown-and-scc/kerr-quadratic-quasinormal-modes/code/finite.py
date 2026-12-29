"""Validated finite collocation systems. No claim for the unresolved omitted modes."""
from pathlib import Path
import charts as approx
from angular import *
from math import ceil,log
import sys,platform,gzip,json,time
I=C(0,1)
def matrix_of(rows): return Mat(rows)
def grid(b,n):
    # z=1-2b/L maps the horizon and infinity to 0 and 1.
    h=2*b; mid=b+b.sqrt()
    knots=[R(0)]
    for side,(x,y) in enumerate(((h,mid),(mid,R(3)))):
        count=ceil(log(float(y/x))/log(5))
        for k in range(1,count+1):
            knots.append((1-h/(x*(y/x)**(R(k)/count))))
        if side==0: interface=count
    knots.append(R(1))
    out=[]
    for j,(l,r) in enumerate(zip(knots,knots[1:])):
        q=n-2+(j==0)+(j==len(knots)-2)
        dz=2/(r-l)
        nodes=[(R(2*k+1)/(2*q)).cos_pi() for k in range(q)]
        z=[(r+l+(r-l)*x)/2 for x in nodes]
        V,J,K=[],[],[]
        for x in nodes:
            v=[R(1),x];d=[R(0),dz];e=[R(0),R(0)]
            for k in range(2,n):
                e.append(2*x*e[-1]+4*dz*d[-1]-e[-2])
                d.append(2*x*d[-1]+2*dz*v[-1]-d[-2])
                v.append(2*x*v[-1]-v[-2])
            V.append(v);J.append(d);K.append(e)
        ends=matrix_of([[sg**k for k in range(n)] for sg in (-1,1)]+
                    [[sg**(k+1)*k*k*dz for k in range(n)] for sg in (-1,1)])
        out.append((z,matrix_of(V),matrix_of(J),matrix_of(K),ends))
    return out,interface
def ang(m,c,n):
    vals,Q=matrix(m,c,n).eig(right=True)
    order=sorted(range(n),key=lambda j:float(vals[j].real))
    check(all(vals[k].real<vals[l].real for k,l in zip(order,order[1:])), "simple ordering")
    V=matrix_of([[Q[i,j]/Q[t,j] for t,j in enumerate(order)] for i in range(n)])
    return [vals[j] for j in order],V
def operator(piece,b,a,w,s,m,E):
    z,F,J,K,_=piece
    W=I*w; P=((1+b)*W-I*m*a/2)/b
    u0=1-s-2*P; u1=4*P+4*W*(1+b)-4; u2=-2*P-4*W+s+3
    v0=1+2*P+(2-8*P)*(1+b)*W-(a*w)**2+2*m*a*w-E
    v1=8*P*W-2*P-4*W*s-4*W+s+1
    rows=[]
    for t,f,d,j in zip(z,F.tolist(),J.tolist(),K.tolist()):
        A=t*(1-t)**2;B=u0+t*(u1+t*u2);D=v0+t*v1
        rows.append([A*k+B*y+D*x for x,y,k in zip(f,d,j)])
    return rows
def verified(A,B):
    # A^{-1} via a point preconditioner, bound all columns by the Neumann lemma.
    n=A.nrows()
    Y=A.mid().inv().mid()
    I=Mat([[int(i==j) for j in range(n)] for i in range(n)])
    D=I-Y*A
    q=max(sum(mag(z) for z in row) for row in D.tolist())
    check(q<R('.5'),'inverse defect',q,n,A[0,0])
    x=Y*B
    rows=x.transpose().tolist()
    e=[plus(q*max(mag(z) for z in row)/(1-q)) for row in rows]
    return Mat([[pad(z,u) for z in row] for row,u in zip(rows,e)]).transpose()
def radial(g,b,a,w,s,m,E,src=None,save=False):
    boundary=len(g)-1; nc=1 if src is None else 2
    table=[]; rows=[[C(0)]*(boundary+nc) for _ in range(boundary)]
    for j,piece in enumerate(g):
        z,F,J,_,ends=piece
        ix=[k for k in (j-1,j) if 0<=k<boundary]
        op=operator(piece,b,a,w,s,m,E)
        F0=ends.tolist()
        op.extend(F0[k-j+1] for k in ix)
        rhs=[[C(0)]*len(ix)+v for v in (src[j] if src else [[C(0)]]*len(z))]
        rhs.extend([[int(t==k) for t in ix]+[0]*nc for k in ix])
        X=verified(matrix_of(op),matrix_of(rhs))
        D=(ends*X).tolist()
        for k in ix:
            sig=1 if k==j else -1
            r=D[3 if sig==1 else 2]
            for t,v in zip(ix+list(range(boundary,boundary+nc)),r):rows[k][t]+=sig*v
        table.append((X,ix,D))
    if src is None:
        # Prescribe one trace at the matching surface. Keep its missing equation as determinant.
        k=ceil(log(float((b+b.sqrt())/(2*b)))/log(5))-1
        k=min(boundary-1,k)
        test=rows[k]
        rows[k]=[int(t==k) for t in range(boundary)]+[-1]
    traces=verified(matrix_of([r[:boundary] for r in rows]),-matrix_of([r[boundary:] for r in rows])).tolist()
    if src is None:
        residual=sum(x*v[0] for x,v in zip(test,traces))
        if not save:return residual
    def coeff(j):
        X,ix,_=table[j]
        return (X*matrix_of([traces[t] for t in ix]+[[int(k==l) for l in range(nc)] for k in range(nc)]))
    out=(g[-1][-1]*coeff(-1)).tolist()[1]
    if src is not None:return out
    state=[]
    for j,(z,F,J,K,ends) in enumerate(g):
        x=(coeff(j)*(1/out[0]))
        state.append(((F*x).entries(),(J*x).entries()))
    return residual,state
def angular_forcing(g,state,a,w,b,E,y,V,nq):
    # Form the same factored numerator as forcing.py but evaluate at interior nodes.
    p=parent_poly((E,y,R(0)))[0]
    t=Poly([v*(-1)**k for k,v in enumerate(p.coeffs())])
    ang=[p,p.derivative(),t,t.derivative()]
    A=I*a; W=I*w; P=((1+b)*W-A)/b
    ap=[A**k for k in range(25)]; wp=[W**k for k in range(9)]; ep=[E**k for k in range(5)]
    x,h=zip(*(R.legendre_p_root(nq,k,weight=True) for k in range(nq)))
    proj=(matrix_of([[v(t)*2*R.pi()*u for v in basis(4,V.nrows())] for t,u in zip(x,h)])*V)
    zs=[]
    for (z,*_), (Y,dY) in zip(g,state):
        for v,r,d in zip(z,Y,dY):
            H=1-v; L=2*b/H; delta=v*L**2
            rp=H/L*d+(W+(2*W-1)/L-4*(L-b)/delta-P*H/L/v)*r
            zs.append((1-b+L,r,rp,1/(L*delta**6)))
    channels=[]
    for mix,name in enumerate(('direct.txt','mixed.txt')):
        keys={}
        with open(name,'rt') as f:
            for line in f:
                i,j,d,k,l,*co=map(int,line.split())
                v=sum(n*ap[o]*wp[m]*ep[s] for o,m,s,n in zip(*[iter(co)]*4))
                keys.setdefault((i,j,d,k),Poly([]))[l]=v
        pol={}
        for (i,j,d,k),v in keys.items():
            pol[d,k]=pol.get((d,k),Poly([]))+v*ang[i]*ang[j]
        Q=matrix_of([[v(t) for t in x] for v in pol.values()])
        G=matrix_of([[fac*r**k*u**(2-d)*v**d for d,k in pol] for r,u,v,fac in zs])
        Z=(G*Q).tolist()
        rhs=matrix_of([[u/(2**(6+mix)*(r-A*t)**7*(r+A*t)**(3*mix)) for t,u in zip(x,row)]
                    for row,(r,*_) in zip(Z,zs)])
        channels.append((rhs*proj).tolist())
    return channels
def solve(k,n,na,nq):
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=1856;ctx.threads=1
    a=1-R(10)**(-k); b=(1-a*a).sqrt()
    g,middle=grid(b,n)

    seed=json.loads(Path('records/charts/'+str(k)+'-96-19-48.jsonl').read_text())
    w=C(*seed['w']).mid()
    def f(t):
        E=ang(2,a*t,56)[0][0]
        return radial(g,b,a,t,2,2,E)
    g0=approx.grid(b,n)[0]
    def locate(t):
        E=approx.ang(2,a*t,56)[0][0]
        return approx.radial(g0,b,a,t,2,2,E)
    prev=w+R('1e-32');old=locate(prev)
    for count in range(10):
        y=locate(w)
        if abs(y)<R('1e-250'):break
        prev,old,w=w,y,(w-y*(w-prev)/(y-old)).mid()
    else: raise ArithmeticError('root',w,y)
    # Analyticity on the test disk requires nonsingular block pivots everywhere.
    # The finite angular eigenvalue is isolated by real ordering.
    big=R('1e-62');h=R('1e-110');small=R('1e-220')
    M=mag(f(pad(w,big)))
    f0=f(w)
    lo=abs((f(w+h)-f0)/h)-M*h/(big*(big-h))
    check(lo*small>mag(f0)+M*small**2/(big*(big-small)),'Rouche',lo,M,f0)
    print(k,n,'Rouche',lo.str(6),M.str(6),abs(f0).str(6),file=sys.stderr,flush=True)
    w=pad(w,small)
    E,Q=ang(2,a*w,56); p=[r[0] for r in Q.tolist()]
    _,state=radial(g,b,a,w,2,2,E[0],save=True)
    ev,V=ang(4,2*a*w,na)
    channels=angular_forcing(g,state,a,w,b,E[0],p,V,nq)
    results=[C(0),C(0)]
    for mode,e in enumerate(ev):
        start=0; src=[]
        for piece in g:
            stop=start+len(piece[0])
            src.append([[f[t][mode] for f in channels] for t in range(start,stop)])
            start=stop
        u=radial(g,b,a,2*w,-2,4,e,src)
        col=[r[mode] for r in V.tolist()]
        amp=[v/(sum(t*t for t in col)*2*w**6) for v in u]
        if mode==0:S=[v*sum(abs(t)**2 for t in col).sqrt()/sum(abs(t)**2 for t in p) for v in amp]
        results=[v+col[0]*t for v,t in zip(results,amp)]
    def packed(z):
        check(z.is_finite(),'nonfinite')
        out=[]
        for t in (z.real,z.imag):
            lo=int((t.lower()*10**25).lower().floor().unique_fmpz())
            up=int((t.upper()*10**25).upper().ceil().unique_fmpz())
            check(up-lo<=2,'width',t)
            out.append([lo,up])
        return out
    T=next(d for d in map(json.loads,open('records/leading/1.jsonl')) if d['k']==k)
    def value(key):
        return C(*[(R(x)/10**30).union(R(y)/10**30) for x,y in T[key][:2]])
    for z,label,re,im in [(sum(results),'Y_total','.1034','-.00506'),(sum(S),'S_total','.10526','-.00498')]:
        check(abs(z-value(label)-C(re,im))<2*b,'finite K',label)
    check(abs(2*(1-w)/b-value('Pstar'))<2*b,'finite detuning')
    return dict(k=k,n=n,na=na,q=nq,panels=len(g),match=middle,w=packed(w),Y_dir=packed(results[0]),
        Y_total=packed(sum(results)),S_dir=packed(S[0]),S_total=packed(sum(S)))
if __name__=='__main__':
    k,n,na,nq=map(int,sys.argv[1].split('-'))
    print(json.dumps(solve(k,n,na,nq),sort_keys=True))
