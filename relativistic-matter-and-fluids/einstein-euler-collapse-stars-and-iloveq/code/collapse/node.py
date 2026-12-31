import css as C
from css import Pair,B,Mat,step,ctx
def eos(k):
    C.k=k
    C.c=k.sqrt()
    C.g=1+k
def velocity(k,theta):
    # signed square root of the slope discriminant
    c=k.sqrt()
    a=(5*k+1)*(5*k+1)
    b=c*(12*k*k*k-6*k*k+16*k+2)
    d=k*(3*k-1)*(3*k-1)-theta*theta*(1+k)*(1+k)
    return ((b*b-4*a*d).sqrt()-b)/(2*a)
def paths(data,n,tangent=None,validate=False,verbose=False):
    z,u,k=data
    theta=B(0)
    if tangent is not None:
        z,u,k,theta=[Pair(a,B(int(tangent==i))) for i,a in enumerate([z,u,k,theta])]
    eos(k)
    s=velocity(k,theta)
    def flat(v):return v if tangent is None else [a.a for a in v]+[a.b for a in v]
    def lift(v):return v if tangent is None else [Pair(a,b) for a,b in zip(v[:3],v[3:])]
    def forward(y,x,h,F,weights,n):
        if verbose:print('step',x.str(5),h.str(5),flush=True)
        out,models=step(lambda t,v:flat(F(t,lift(v))),x,h,y,n,weights[:len(y)],validate=validate)
        if validate and tangent is None:C.physical(x,h,models,C.sonic(s,split=theta)[0] if x==0 and h==B(1)/128 else None)
        return out
    def inner():
        y=flat(C.centre(z,u))
        x=B(0)
        while x<B(5)/8:
            h=min(B(5)/8-x,B(1)/16 if x==0 else min(x/4,B(1)/16))
            y=forward(y,x,h,lambda t,v:C.rhs(t,v,None),[1,1,1,64,64,64],n)
            x+=h
        return y
    def outer():
        a,b=C.sonic(s,split=theta)
        h=B(1)/128
        Y=forward(flat(b),B(0),h,lambda t,v:C.sonic_rhs(t,v,a,None),[1,1,2,512,512,1024],max(n,100) if validate else n)
        y=[p+h*q for p,q in zip(flat(a),Y)]
        x=1-h
        while x>B(5)/8:
            h=-min((1-x)/4,x-B(5)/8)
            y=forward(y,x,h,lambda t,v:C.regular(t,v,None),[1,1,1,128,128,128],n)
            x+=h
        return y
    try:
        if tangent==3:return [ -v for v in outer()]
        if tangent in (0,1):return inner()
        return [v-w for v,w in zip(inner(),outer())]
    finally:eos(B(1)/3)
def refine(data,n):
    cols=[paths(data,n,j) for j in range(3)]
    J=Mat([a[3:] for a in cols]).transpose()
    f=Mat(3,1,cols[2][:3])
    print('F',n,[a.str(5) for a in f.entries()],flush=True)
    data=[(a-b).mid() for a,b in zip(data,J.solve(f).entries())]
    print([a.str(100,radius=False) for a in data],flush=True)
    return data
if __name__=='__main__':
    data=[B('1.257'),B('.659'),B('.8896244')]
    for n in [12,16,24,36,60,93]:data=refine(data,n)

def certify(data):
    X=[a+B(0,'1e-68') for a in data]
    f=Mat(3,1,paths(data,108,validate=True))
    print("double node residual", [a.str(6) for a in f.entries()],flush=True)
    cols=[paths(X,45,j,True)[3:] for j in range(4)]
    J=Mat(cols[:3]).transpose()
    print("double node Jacobian", [a.str(7) for a in J.entries()],flush=True)
    root=[a-b for a,b in zip(data,J.solve(f).entries())]
    print("node image", [a.str(66) for a in root],flush=True)
    assert all(v.contains_interior(w.union(t)) for v,w,t in zip(X,root,data))
    speed=-J.solve(Mat(3,1,cols[3]))[2,0]
    print("dk/dtheta",speed.str(10),flush=True)
    assert speed<0
    eos(root[2])
    s=velocity(root[2],B(0))
    a,b=C.sonic(s,split=B(0))
    mu=(a[0]-b[0])*(1-C.c*s)+(s-b[1])*(1-C.c*a[0])
    assert mu>0
    print("double sonic derivative",mu.str(22))
    eos(B(1)/3)
    paths(X,45,validate=True)
    return root
seed=['1.257599767300667636747007817350444743921927022599647315080042362146702492167003236302384203919029622', '0.6585473102899345912894217065423022370167984100584066180381537391973314333818206702312308052561848527', '0.8896244184980101374908201836647694016727112252049955548189875685107377365009587740132669093742753482']
