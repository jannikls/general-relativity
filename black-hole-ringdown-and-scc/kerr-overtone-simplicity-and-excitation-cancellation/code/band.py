"""Bounds between samples via a holomorphic logarithm. Spin units 1e-7."""
from samples import *
base=8975000
step=1000
nodes=[base+i*step for i in range(-25,36)]
extra=[base+1,base+100]
rho=R('.00175')
def bandvalue(k):
    try:return sample(k,10**7)
    except Exception as e:raise RuntimeError('band '+str(k)+' '+str(e)) from None
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(9) as p:
        for r in p.imap(bandvalue,nodes+extra):print(*r,sep=',',flush=True)
def logbound(B,h):
    l,u,a,w,A,p,q,g,r,t,Q,b=B
    # cover a disk around every spin up to 0.00025 from the center
    import models
    X,V=models.setup((a,h,w,A,p,q,g,r,t))
    cd,_=models.data(X,V)
    x,y,z,U,j,k=[u.enclosure() for u in cd]
    D=x,y,z-2*x,U-2*y,j-z+x,k-U+y
    a=C(a)+box(h)
    w=w+box(h*abs(p)+r)
    A=A+box(h*abs(q)+r*abs(g)+t)
    _,d,_,b,r1,t1=D
    P,L,F,G=j,-r1-1,b+1+r1+t1,-(1+r1+t1)
    v=scatter.ray
    z0=R('1.0001')
    X=1-1/z0
    T=R(65)
    eta=-(v*P).real
    assert P.imag>0 and eta>0 and abs(z0+v*T)>T
    # norm sup t^2 |y_t|, start from 1 at infinity
    c=(abs(v)*(abs(L)+abs(d))+abs(v)**2*(abs(F)+abs(G)/T))/(T*eta)
    assert c<1
    E=abs(v)**2*(abs(F)+abs(G)/T)/(eta*(1-c))
    # inward propagation in norm max(|y|,|y_z|/3)
    K=(1+E/T+E/(T*T)).log()
    low=R(0)
    for i in range(130):
        high=T if i==129 else min(T,R('0.00005')*R('1.13')**i)
        if high<=low:continue
        z=z0+v*span(low,high)
        Z,W=z.abs_lower(),(z-1).abs_lower()
        assert Z>0 and W>0
        K+=abs(v)*(high-low)*max(R(3),(abs(P)+abs(L)/Z+abs(d)/W+(abs(F)+abs(G)/Z)/(Z*W*3)).upper())
        low=high
    assert low==T
    # horizon coefficient geometric bound |u_n| <= 500^n

    for i in range(64):
        al,be,ga=abc(D,i)
        assert abs(be)+abs(ga)/500<500*al.abs_lower(),(i,al)
    x,y,z,U,j,k=D
    assert (2+abs(z)/64+abs(U)/4096)+(1+abs(j)/64+abs(k)/4096)/500<500*(1-abs(x)/64-abs(y)/4096)
    H=1/(1-500*X)
    assert H-1<1
    H1=500*H*H
    h0=(1-a*a).sqrt()
    R0=1-h0+2*h0*z0
    pref=(I*w*R0).exp()*(2*h0*z0)**(3+2*I*w)*C(X)**((1+d)/2)
    fac=abs(pref**2/(8*h0**3*z0*(z0-1)))
    M=2*K+(fac*(H*3+H1)/(r*(1-Q)*(2-H))).upper().log()
    return M

def validate_domains():
    rows=list(csv.reader(open(ROOT/'bandpaths.csv')))
    assert len(rows)==24
    for n in (5,6):
        for i,k in enumerate(range(8952500,9010000,5000)):
            row=rows[(n-5)*12+i]
            assert int(row[3])==n and int(row[0])==k*1000-20100000 and int(row[1])==k*1000+20100000
            B=readrow(row)
            D=readrow(next(x for x in path(n) if int(x[0])<=k*1000<=int(x[1])))
            assert inside(D,B,R(k)/10**7)
            assert logbound(B,R('.002001'))<1100
            assert abs(B[3])+abs(B[5])*R('.002001')+B[8]<R("1.1")

def newton(indices,values,shift=False):
    x=[R(i-base)/step for i in indices]
    c=[values[i] for i in indices]
    for j in range(1,len(x)):
        for i in range(len(x)-1,j-1,-1):
            c[i]=(c[i]-c[i-1])/(x[i]-x[i-j])
    def at(t):
        val=P([c[-1]]) if shift else c[-1]
        u=P([t.mid(),1]) if shift else t
        q=R(2600)
        for i in range(len(x)-2,-1,-1):
            val=(u-x[i])*val+c[i]
        if shift:val=val(C(t-t.mid()))
        for y in x:q*=abs(t-y)*step/(rho*10**7)
        return val,q.upper()
    return at

def lift(L):
    # identify a continuous log using divided differences from one close pair
    ids=[base]
    for k in extra+[base+step*i for i in range(1,36)]+[base-step*i for i in range(1,26)]:
        idx=sorted(ids,key=lambda i:abs(k-i))[:5]
        v,e=newton(idx,L)(R(k-base)/step)
        assert abs(v-L[k])+e<2*R.pi()
        ids.append(k)

def continuous(seq):
    validate_domains()
    logs=[]
    assert [int(r[0]) for r in seq]==nodes+extra
    for j in [7,10]:
        f={int(r[0]):C(r[j],r[j+1]) for r in seq}
        assert all(1<abs(x)<10 for x in f.values())
        L={i:x.log() for i,x in f.items()}
        lift(L)
        logs.append(L)
    gaps=[]
    rows=[]
    for i,k in enumerate(nodes[:-1]):
        start=max(0,min(i-7,len(nodes)-16))
        functions=[newton(nodes[start:start+16],L,True) for L in logs]
        gap=newton(nodes[start:start+16],{int(x[0]):R(x[-1])**2 for x in seq},True)
        for j in range(10):
            l=k+j*100
            t=(span(R(l),R(l+100))-base)/step
            Sg,eg=gap(t)
            gaps.append(((Sg.real+R(0,eg*5/2600)).sqrt(),l))
            pair=[]
            mags=[]
            for fun in functions:
                v,e=fun(t)
                pair.append((v+box(e)).exp())
                mags.append((v.real+R(0,e)).exp())
            pair.append(sum(pair))
            mags.append(abs(pair[2]))
            rows.append([l,l+100,*[y for x,m in zip(pair,mags) for y in (x.real,x.imag,m)]])
    upper=min(x.upper() for x,l in gaps)
    pos=[l for x,l in gaps if not x>upper]
    print('minimum',min(x.lower() for x,l in gaps),upper,min(pos),max(pos)+100)
    assert R('.06667299')<min(x.lower() for x,l in gaps)<=upper<R('.06667303')
    assert min(pos)>=8969000 and max(pos)+100<=8969300
    for row,(v,k) in zip(rows,gaps,strict=True):
        assert row[0]==k
        row.append(v)
    print('continuous bounds'  ,[(min(x[j].lower() for x in rows).str(7),max(x[j].upper() for x in rows).str(7)) for j in [4,7,10]])
    for j in (4,7):
        bound=max(x[j].lower() for x in rows)
        possible=[x[0] for x in rows if not x[j]<bound]
        print('peak in',min(possible),max(possible)+100,'attained max above',bound.str(8),flush=True)
        a,b=(8989400,8989700) if j==4 else (8994900,8995300)
        assert (R('6.98309') if j==4 else R('7.60766'))<bound
        assert max(x[j].upper() for x in rows)<(R('6.98310') if j==4 else R('7.60767'))
        assert a<=min(possible)<=max(possible)+100<=b
    assert all(R("6.64")<x[4]<R("6.984") and R("7.12")<x[7]<R("7.608") and R(".48")<x[10]<R(".804") for x in rows)
    return [[x[0],x[1],*[u.str(16,more=True) for u in x[2:]]] for x in rows]
