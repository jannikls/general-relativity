from modes import *
import numpy as np,ctypes as ct,functools
lib=ct.CDLL('./tube.so')
D=ct.c_double;J=ct.c_int
lib.tube.argtypes=[J,J]+[D]*6+[J,D,ct.POINTER(D)]
def tube(s,m,w,r,E,e,N=16,L=33):
    out=(D*3)()
    err=lib.tube(s,m,w.real,w.imag,r,E.real,E.imag,e,N,L,out)
    return (complex(out[0],out[1]),out[2]) if not err else (1j,1e50)
@functools.lru_cache(None)
def sph(s,m,n):
    l0=max(s,m)
    X=acb_mat(n+2,n+2)
    for i in range(n+2):
        l=i+l0
        X[i,i]=-R(m*s)/(l*(l+1))
        if i:
            X[i,i-1]=X[i-1,i]=(R((l*l-m*m)*(l*l-s*s))/(4*l*l-1)).sqrt()/l
    Y=X*X
    M=lambda A:acb_mat([[A[i,j] for j in range(n)] for i in range(n)])
    A=M(X);B=M(Y)
    T=acb_mat(n,n)
    for i in range(n): T[i,i]=(i+l0)*(i+l0+1)
    return A,B,T,np.array(A.tolist(),complex),np.array(B.tolist(),complex),np.array(T.tolist(),complex),X,Y
def estimate(s,m,w,n=20):
    _,_,_,a,b,t,*_=sph(s,m,n)
    E,V=np.linalg.eig(t+2*s*w*a-w*w*b)
    idx=np.argsort(E.real)
    return E[idx],V[:,idx]
if __name__=="__main__" and sys.argv[1]=="test":
    ctx.prec=256
    for s,m in [(1,0),(2,2)]:
        for w in [-2+.1j,.1j,.9+.1j,2+.1j,5+.1j,5+4.2j,0+4.2j]:
            print(s,m,w)
            for E in estimate(s,m,w)[0][:5]:
                z,e=tube(s,m,w,0,E,0)
                print('%.2g%+.2gj'%(E.real,E.imag),'%.3g%+.3gj'%(z.real,z.imag),'%.2g'%(e/abs(z)),['%.2g'%(tube(s,m,w,h,E,5*h)[1]/abs(z)) for h in (.01,.001,.0001)])


def hull(w,rad,s,m,n):
    # Gerschgorin comparison after a fixed finite change of basis.
    X,Y,T,_,_,_,x,y=sph(s,m,n)
    E,V=estimate(s,m,w,n)
    V=acb_mat(V.tolist());W=V.inv()
    z=C(w);r=R(rad)
    A=W*((T+2*s*z*X-z*z*Y)*V)
    B=W*((2*s*X-2*z*Y)*V)
    F=W*(Y*V)
    def normrow(Q,i):
        return sum(abs(Q[i,j]) for j in range(n))
    # Cross blocks (only final two coordinates couple).
    H=acb_mat([[2*s*z*x[i,n+j]-z*z*y[i,n+j] for j in range(2)] for i in range(n)])
    H1=acb_mat([[2*s*x[i,n+j]-2*z*y[i,n+j] for j in range(2)] for i in range(n)])
    H2=acb_mat([[y[i,n+j] for j in range(2)] for i in range(n)])
    L,L1,L2=W*H,W*H1,W*H2
    P,P1,P2=H.transpose()*V,H1.transpose()*V,H2.transpose()*V
    # tail treated as one Hilbert block, finite coordinates use sup
    centers=[C(complex(A[i,i])) for i in range(n)]
    deriv=[C(complex(B[i,i])) for i in range(n)]
    ep=[abs(A[i,i]-centers[i])+r*abs(B[i,i]-deriv[i])+r*r*abs(F[i,i]) for i in range(n)]
    rows=[]
    for i in range(n):
        rows.append([abs(A[i,j])+r*abs(B[i,j])+r*r*abs(F[i,j]) if i!=j else R(0) for j in range(n)]
                    +[sum(abs(L[i,j])+r*abs(L1[i,j])+r*r*abs(L2[i,j]) for j in range(2))])
    rows.append([sum(abs(P[j,i])+r*abs(P1[j,i])+r*r*abs(P2[j,i]) for j in range(2)) for i in range(n)]+[R(0)])
    l=n+max(s,m);u=abs(z)+r
    tail=l*(l+1)-u*u-2*s*u
    return centers,deriv,ep,rows,tail

def isolated(s,m,w,rad,J,n=16):
    z,b,err,M,t=hull(w,rad,s,m,n)
    R0=[sum(row) for row in M]
    D0=[err[i]+abs(b[i])*R(rad) for i in range(n)]
    gap=min([(t-R0[-1]).lower()]+[(z[i].real-D0[i]-R0[i]).lower() for i in range(J,n)])
    if not all(z[i].real+D0[i]+R0[i]<gap for i in range(J)):return
    discs=[]
    for i in range(J):
        for k in range(n):
            if k==i:continue
            room=abs(z[i]-z[k])-D0[k]-D0[i]-R0[k]-R0[i]
            if not room>0:return
        if not t-z[i].real-D0[i]-R0[-1]-R0[i]>0:return
        # choose by direct checked inequalities (rescale i, other rows fixed).
        ok=False
        for power in range(18,-1,-1):
            q=2**power
            rr=err[i]+R0[i]/q
            if not t-R0[-1]-q*M[-1][i]>z[i].real+rr+abs(b[i])*rad:continue
            if all(k==i or abs(z[i]-z[k])>rr+abs(b[i])*rad+D0[k]+R0[k]+q*M[k][i] for k in range(n)):
                ok=True;break
        if not ok:return
        discs.append((z[i],b[i],rr.upper()))
    return discs

def up(x):
    v=float(x.upper())
    assert R(v*1.00000001+1e-25)>x
    return v*1.00000001+1e-25
def walk(s,m,J):
    alternate=ctx.prec==384
    # Exact rational corners. Cover each segment with a disk per angular sheet.
    corners=[C(-2,R(1)/10),C(5,R(1)/10),C(5,R(21)/5),C(-2,R(21)/5)]
    done=[];ncalls=0;worst=0.;nw=0
    def cell(a,b,dep=0):
        nonlocal ncalls,worst,nw
        assert dep<21,(s,m,a,b)
        mid=(a+b)/2
        w=complex(mid);rad=up(max(abs(a-C(w)).upper(),abs(b-C(w)).upper()))
        if rad>(.030 if alternate else .047):
            cell(a,mid,dep+1);cell(mid,b,dep+1);return
        iso=isolated(s,m,w,rad,J,(16 if abs(w)<5 else 19)+(2 if alternate else 0))
        if not iso:
            cell(a,mid,dep+1);cell(mid,b,dep+1);return
        nw+=1
        data=[]
        for i,(z,g,r) in enumerate(iso):
            def arc(l,h,d):
                nonlocal ncalls,worst
                md=(l+h)/2
                t=complex(md);er=up(max(abs(l-C(t)).upper(),abs(h-C(t)).upper()))
                center=z+g*(C(t)-C(w)); e=complex(center)
                eR=up(r+er*abs(g)+abs(C(e)-center))
                N,L=(22,63) if abs(t)>3.5 else (16,42)
                if alternate:N,L=(23,65) if abs(t)>3.5 else (17,44)
                f,df=tube(s,m,t,er,e,eR,N,L);ncalls+=1
                if df>=(.94 if alternate else .975)*abs(f):
                    if d>=6 and r>R('1e-9'):return False
                    if d>=14:return False
                    return arc(l,md,d+1) and arc(md,h,d+1)
                assert R(df)<R(976)/1000*abs(C(f))
                worst=max(worst,df/abs(f))
                centers.append(f)
                return True
            centers=[]
            if not arc(a,b,0):
                cell(a,mid,dep+1);cell(mid,b,dep+1);return
            data.append((z+g*(a-C(w)),z+g*(b-C(w)),r,centers))
        done.append(data)
    for k in range(4):
        cell(corners[k],corners[(k+1)%4])
        print('edge',s,m,k,len(done),ncalls,time.time(),flush=True)
    total=R(0);count=0;trace=[]
    for j,row in enumerate(done):
        sums=[]
        nxt=done[(j+1)%len(done)]
        for l,h,r,centers in row:
            before=total
            p=[a for a in nxt if not abs(a[0]-h)>r+a[2]]
            assert len(p)==1
            targets=centers[1:]+[p[0][3][0]]
            for v,w in zip(centers,targets):
                # exact dyadic centres. intersecting discs each subtend < pi/2.
                d=(C(w)/C(v)).arg()
                assert abs(d)<R.pi()
                total+=d
                count+=1
            sums.append([nxt.index(p[0]),len(centers),((total-before)/(2*R.pi())).str(18)])
        assert len({i for i,n,v in sums})==J
        trace.append(sums)
    turns=total/(2*R.pi())
    assert turns.unique_fmpz() is not None
    return dict(s=s,m=m,J=J,turns=str(turns),index=int(turns.unique_fmpz()),arcs=count,
        angular_cells=len(done),calls=ncalls,max_fraction=worst,trace=trace)
if __name__=="__main__" and sys.argv[1]!="test":
    ctx.prec=int(sys.argv[1])
    for key in sys.argv[2:]:
        s,m=map(int,key)
        print('begin',key,time.time(),flush=True)
        a=walk(s,m,7)
        print(a['index'],a['arcs'],a['max_fraction'],flush=True)
        emit('wind'+key+'_'+sys.argv[1],[a])
