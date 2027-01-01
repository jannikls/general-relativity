if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Numerical cross-check of all 180 projections with sampled functions,
complex-step derivatives and weighted reorthogonalization. Not interval quadrature."""
from overlap import phase,noise,pi,chi,need,R,C,I,B,ctx
from flint import arb_mat as Mat
import json
ctx.prec=384
ref=list(map(json.loads,open('logs/setB-512.fisher')))[1:]
step=I*R(2)**-115
def integrands(v,e,X):
    lv=v.log()
    def f(j):
        a,b,c,d=[C(val)+(step if k==j else 0) for k,val in enumerate([0,e,chi,R('.1')])]
        w=v*(a/3+(e/b).log()/5).exp()
        return (phase(w,w.log(),b,c,d).imag/step.imag).mid()
    D=[R(1),v**3]+[f(j) for j in range(4)]
    u=3/(128*e*v**5)
    L2=-R(87616)/(3*25**5)
    L0=R(45457776)/(3*4075*25**5)
    P={'linear_dip':-4*B/(7*v*v),'heat25':10*chi*(1+3*chi**2)*X**3*v**5*lv/3,
       'heat35':20*X**3*(chi+33*chi**3/16)*v**7,'heat40':40*X**4*v**8*lv/3,
       'S3':440*X**3*(R(868)/25+R(156)/25)*R(3900).sqrt()/25**4*v**7,
       'M4':150*X**4*R(159744)/244140625*v**8*lv,
       'Love':-6*X**4*((37-33*X)*L2+11*(1-X)*L0)*v**10,
       'S2sq':-(R(60763)/84+44*X)*X**4*(R(32)/5*R(3900).sqrt()/25**3)**2*v**10}
    P['heat']=P['heat25']+P['heat35']+P['heat40']
    P['neutral_sum']=sum(P[j] for j in ('heat','S3','M4','Love','S2sq'))
    return D,{k:u*w for k,w in P.items()}
def test(row,order):
    d=row['det']
    a,b=[R(str(x)) for x in row['masses']]
    X=a/(a+b); e=X*(1-X); M=(a+b)*R('4.925491e-6')
    hi=1/(6*R(6).sqrt()*pi*M)
    lo=R({'ET':'3','LVK':'20','LISA':'.0001'}[d])
    if d=='LISA':
        lo=max(lo,(hi**(-R(8)/3)+126000000*256*pi**(R(8)/3)*M**(R(5)/3)*e/5)**(-R(3)/8))
    V=(hi/lo).log()
    nodes=[R.legendre_p_root(order,j,weight=True) for j in range(order)]
    vals=[]; wt=[]
    for k in range(12):
        for t,w in nodes:
            f=lo*(V*(2*k+1+t)/24).exp()
            v=(pi*M*f)**(R(1)/3)
            wt.append(w/(noise(d,f,f.log())*v**4))
            D,P=integrands(v,e,X)
            vals.append(D+[P[key] for key in row['fisher']])
    norm=sum(wt)
    vectors=[[((w/norm).sqrt()*x).mid() for w,x in zip(wt,col)] for col in zip(*vals)]
    def dot(u,v): return sum(x*y for x,y in zip(u,v)).mid()
    def project(x,basis):
        for _ in range(2):
            for q in basis:
                a=dot(x,q)
                x=[(y-a*z).mid() for y,z in zip(x,q)]
        return x
    basis=[]; out=[]
    for j in range(6):
        x=project(vectors[j],basis)
        n=dot(x,x).sqrt()
        basis.append([(a/n).mid() for a in x])
        if j in [1,5]:
            for key,vec in zip(row['fisher'],vectors[6:],strict=True):
                x=project(vec,basis)
                val=3/dot(x,x).sqrt()
                target=R(row['fisher'][key][int(j==5)])
                need(abs(val/target-1)<R('2e-10'),key,val,target)
                out.append(val)
    return out
for row in ref:
    a=test(row,20); b=test(row,32)
    error=max(abs(x/y-1).upper() for x,y in zip(a,b))
    need(error<R('1e-10'))
    print('Fisher',row['det'],row['masses'],'20 values within 2e-10 relative, order change',error.str(5),flush=True)
print('PASS independent 180 Fisher values')
