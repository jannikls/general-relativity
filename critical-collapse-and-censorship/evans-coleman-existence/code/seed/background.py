"""One-pressure Taylor atlas and a posteriori continuation, adapted from the local EOS proof."""
from flint import arb as B, arb_poly as P, arb_series as S, arb_mat as Mat, ctx
from shooting import coeff,sonic
import algebra as alg
from algebra import Tail
if not __debug__:raise RuntimeError('checks required')
ctx.prec=420
q=B(1)/3
z0,u0,v1=[B(a).mid() for a in ['0.8086689563184428294767865472184648204797877604668440223138121814982359545668381524367924728041774910', '5.820980131635416401067082557979200305857298994828043566595969733798269522744263703409249840991349013', '0.1124394013880983362237630276031351166553144329351503727933942411103425934995840838704189928999025985']]
n0=(8*u0/(3*z0*z0)-1).mid()
a1=(v1*B(3).sqrt()).mid()
def norm(p):
    return sum(map(abs,p.coeffs()),B(0)).upper()
def grid():
    for k,path in [('c',[0,2,3,4,5,7,10,14,20,28,40,52,64]),
                   ('s',[128,112,105,95,82,64]),
                   ('s',[128,144,151,161,175,195,222,260,300,340,370,392])]:
        yield [(k if i==0 else '',B(x)/128,B(y-x)/128) for i,(x,y) in enumerate(zip(path,path[1:]))]
def poly(q,x,h,k,y,n):
    # cleared rows F(u,y) - M(u,y) u y'
    a,b=y
    Z=[[a],[b]]
    if k:
        ctx.cap=2
        jac=[]
        for j in range(2):
            A=S([a,1-j]);B0=S([b,j])
            m,l,da,F=coeff(q,S([x]),A,B0)
            jac.append(((da/(2*l))[1] if k=='c' else 0,(F/(2*l))[1] if k=='s' else -(F/(2*l))[1]))
        c,d=jac[0];e,f=jac[1]
    for i in range(1,n+1):
        ctx.cap=i+int(bool(k))
        t=S([x,h])
        m,l,da,F=coeff(q,t,S(Z[0]),S(Z[1]))
        inv=1/(2*l)
        if k=='c':
            A=(inv*da)[i]
            G=(inv*F/(t-1))[i]
        elif k=='s':
            A=(inv*da*h/t)[i-1]
            G=(inv*F/t)[i]
        else:
            I=inv*h/t
            A=(I*da)[i-1];G=(I*F/(t-1))[i-1]
        if k:
            det=(i-c)*(i-f)-d*e
            v,w=((i-f)*A+e*G)/det,((i-c)*G+d*A)/det
        else:v,w=A/i,G/i
        Z[0].append(v.mid());Z[1].append(w.mid())
    return list(map(P,Z))

def residual(x,h,k,Y):
    u=P([0,1])
    t=x+h*u
    a,n=Y
    da,dn=[u*y.derivative() for y in Y]
    g=1+q
    L=g*(1-a+(1-q)*t*n)-2*(1+q*a)
    A=(1-a)*(g*(1+q*a)*t*n-((3*q+1)*a+2))
    F=-(n*n*t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
        +n*(a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2)+2*(3*q+1)*a+4)
    d=1 if k=='c' else t
    b=1 if k=='c' else h*u
    r=2*L*d*da-b*A
    s=2*L*t*dn-F if k=='s' else 2*L*d*(t-1)*dn-b*F
    return max(norm(r),norm(s))

m=32
alg.N=m
def jac(x,h,k,q,Y,tol):
    # Mean value Jacobian of normalized Euler RHS on entire Wiener tube
    def inflate(p):
        return Tail(P([p[i]+B(0,tol) for i in range(m+1)]),norm(p.right_shift(m+1))+tol)
    a,n=map(inflate,Y)
    t=Tail(P([x,h]));u=Tail(P([0,h]))
    g=1+q
    L=g*(1-a+(1-q)*t*n)-2*(1+q*a)
    ia=-g-2*q;ib=g*(1-q)*t
    V=g*(1+q*a)*t*n-((3*q+1)*a+2)
    A=(1-a)*V
    Aa=(1-a)*(g*q*t*n-3*q-1)-V
    An=(1-a)*g*(1+q*a)*t
    v=t*(a*q*g*(t-1)+q*q*(1-3*t)+q*(t-1)+4*t-2)
    w=a*(3*q+1-(13*q+3)*t)+(2*q-8)*t+2
    F=-(n*n*v+n*w+2*(3*q+1)*a+4)
    Fa=-(n*n*t*q*g*(t-1)+n*(3*q+1-(13*q+3)*t)+2*(3*q+1))
    Fn=-(2*n*v+w)
    d=(1 if k=='c' else u/t)/(2*L)
    r=1/(2*L*t) if k=='s' else d/(t-1)
    G=[[d*(Aa-A*ia/L),d*(An-A*ib/L)],[r*(Fa-F*ia/L),r*(Fn-F*ib/L)]]
    mag=lambda a:norm(a.p)+a.e
    div=1/(2*L) if k=='c' else 1/(2*L*t)
    return G,max(mag(div).upper(),mag(div if k=='s' else div/(t-1)).upper())
def advance(G,initial,res):
    # Homogeneous transfer (col 0), additive errors (col 1).
    A=[Mat([[w.p[i] for w in row] for row in G]) for i in range(m+1)]
    eye=Mat([[1,0],[0,1]])
    E=[Mat([[1,0,0],[0,1,0]])]
    b=Mat([[0,0,B(0,res)],[0,0,B(0,res)]])
    for j in range(1,m+1):
        v=b
        for i in range(j):v=v+A[j-i]*E[i]
        W=j*eye-A[0]
        inv=Mat([[W[1,1],-W[0,1]],[-W[1,0],W[0,0]]])/(W[0,0]*W[1,1]-W[0,1]*W[1,0])
        E.append(inv*v)
    g=max(sum((norm(w.p)+w.e)*b for w,b in zip(row,(1,8))).upper()/a for row,a in zip(G,(1,8)))
    assert g<m+1,(g,[[float(norm(w.p)+w.e) for w in row] for row in G])
    end=[];bounds=[]
    for j in range(3):
        p=[P([z[i,j] for z in E]) for i in range(2)]
        tail=max((norm(sum(w.p*z for w,z in zip(row,p)).right_shift(m+1))+sum(w.e*norm(z) for w,z in zip(row,p))).upper() for row in G)
        e=8*(tail+int(j==2)*res)/(m+1-g)
        end.append([v(B(4)/5)+B(0,e*(B(4)/5)**(m+1)) for v in p])
        bounds.append(max(map(norm,p))+e)
    X=Mat(initial.tolist()+[[0,1]])
    return Mat(end).transpose()*X,[sum(bounds[i]*abs(X[i,j]) for i in range(3)) for j in range(2)]

def prove(N,debug=False):
    data=[]
    ends=[]
    tol=B("1e-72")
    free=B("1e-78")
    worst=B(0)
    defect=B(0)
    for ip,path in enumerate(grid()):
        y=[B(-1),n0] if not ip else [a1,sonic(q,a1)]
        for k,x,r in path:
            h=r*5/4
            Y=poly(q,x,h,k,y,N)
            res=residual(x,h,k,Y)
            defect=max(defect,res.upper())
            a,n=[p[0] for p in Y]
            if k=='c':
                V=Mat([[0,0],[1,0]])
            elif k=='s':
                A=a+B(0,tol);T=n+B(0,tol)
                diff=2*(1-q*q)*T+q-3-A*(5*q+1)
                assert diff>1
                V=Mat([[1,0],[((5*q+1)*T-3*q-1)/diff,0]])
            else:
                V=V+Mat([[0,yy-pp[0]] for yy,pp in zip(y,Y)])
            ctx.cap=m+1
            G,f=jac(x,h,k,q,Y,tol)
            V,b=advance(G,V,f*res)
            size=(b[0]*free+b[1]).upper()
            worst=max(worst,size)
            if debug:print(ip,float(x),float(res),float(size),*[u.str(4) for u in V.entries()],flush=True)
            assert size<tol
            data.append((x,h,Y))
            y=[p(B(4)/5) for p in Y]
        ends.append((V,y))
    (c,v),(s,w)=ends[:2]
    J=Mat([[c[i,0],-s[i,0]] for i in range(2)])
    b=Mat([[c[i,1]-s[i,1]+v[i]-w[i]] for i in range(2)])
    d=Mat([[J[1,1],-J[0,1]],[-J[1,0],J[0,0]]])*b/(J[0,0]*J[1,1]-J[1,0]*J[0,1])
    print("match Jacobian",J,"Newton",d)
    assert all(abs(v)<free for v in d.entries())
    print("PASS background",len(data),"disks",N,"defect",defect.str(6),"full disk error",worst.str(6))
    print("central n", (n0+B(0,free)).str(72),"sonic a",(a1+B(0,free)).str(72))
    return data

def header(data):
    with open('.build/atlas.hpp','w') as f,open('.build/fields','w') as out:
        print('static const char atlas[] = R"DATA(',file=f)
        for x,h,Y in data:
            print(int((x*512).unique_fmpz()),int((h*512).unique_fmpz()),file=f)
            print(int((x*512).unique_fmpz()),int((h*512).unique_fmpz()),file=out)
            for p in Y:
                approx=[p[j].mid().str(22,radius=False) for j in range(60)]
                loss=norm(p-P(list(map(B,approx))))+B('1e-72')
                assert loss<B('1e-16')
                print(*approx,'1e-16',file=f)
                full=[p[j].mid().str(92,radius=False) for j in range(261)]
                assert norm(p-P(list(map(B,full))))<B("1e-82")
                print(*full,file=out)
        print(')DATA";',file=f)
    print("PASS native Cauchy transfer, spectral atlas l1 error < 2e-72 per field")
def load():
    with open('.build/fields') as f:
        for path in grid():
            for kind,x,r in path:
                assert list(map(int,next(f).split()))==[int((x*512).unique_fmpz()),int((r*640).unique_fmpz())]
                yield kind,x,r,[P([B(v) for v in next(f).split()]) for _ in range(2)]
if __name__=="__main__":
    header(prove(260))
    from pathlib import Path
    lines=Path('fields').read_text().splitlines()
    assert abs(n0-B(lines[2].split()[0]))<B('1e-90')
    assert abs(a1-B(lines[37].split()[0]))<B('1e-90')
