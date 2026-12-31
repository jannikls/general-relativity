from node import eos,C,Pair,B,Mat,step,ctx
def exterior(y):
    q,v,w=y
    c,g=C.c,C.g
    j=-w*g*v/(1-v*v)
    h=w*g*(1+v*v+q*v)/(1-v*v)
    def char(c):
        d=1+c*v+q*(v+c)
        return (-(1+c*v)*h-(v+c)*j-2*c*v+2*c/g*(d*j+v+c))/d
    p,r=char(c),char(-c)
    return [h-1-q*j,(1-v*v)*(p+r)/2,w*g*(p-r)/(2*c)]
def residual(data,n,tangent=None,validate=False,verbose=False):
    z,u,s,k,end=data
    if tangent is not None:
        z,u,s,k=[Pair(a,B(int(tangent==i))) for i,a in enumerate([z,u,s,k])]
    eos(k)
    def flat(v):return v if tangent is None else [a.a for a in v]+[a.b for a in v]
    def lift(v):return v if tangent is None else [Pair(a,b) for a,b in zip(v[:3],v[3:])]
    def forward(y,x,h,F,n,kind):
        if verbose:print(kind,x.str(5),h.str(5),max(a.rad() for a in y).str(4),flush=True)
        weights=[4,1,1,2048,512,512]
        out,models=step(lambda t,v:flat(F(t,lift(v))),x,h,y,n,weights[:len(y)],validate=validate)
        if validate and tangent is None:
            if kind=='interior':C.physical(x,h,models)
            if kind=='sonic':
                C.physical(x,h,models,a)
                for i in range(8):
                    t=-B(2*i+1,1)/16
                    X=1-h*t
                    z,b,u=[A+h*t*(m.p(t)+B(0,m.e)) for A,m in zip(a,models)]
                    assert u>0 and z>0 and (X*b)**2<1
                    assert 1+2*X**2*u*(1+k*(X*b)**2+C.g*b/z)/(1-(X*b)**2)>0
            if kind=='exterior':
                for i in range(8):
                    t=B(2*i+1,1)/16
                    q,v,w=[m.p(t)+B(0,m.e) for m in models]
                    assert w>0 and v*v<1 and 1+2*w*(1+k*v*v+C.g*v*q)/(1-v*v)>0
        return out,models
    def inner():
        y=flat(C.centre(z,u))
        x=B(0)
        while x<B(5)/8:
            h=min(B(5)/8-x,B(1)/16 if x==0 else min(x/4,B(1)/16))
            y,_=forward(y,x,h,lambda t,v:C.rhs(t,v,None),n,'interior')
            x+=h
        return y
    try:
        if tangent in (0,1):return inner()[3:]+[B(0),B(0)]
        a,b=C.sonic(s)
        h=B(1)/256
        Y,models=forward(flat(b),B(0),h,lambda t,v:C.sonic_rhs(t,v,a,None),max(n,98) if validate else n,'sonic')
        if not validate:
            R,_=forward(flat(b),B(0),-h,lambda t,v:C.sonic_rhs(t,v,a,None),n,'sonic')
        else:R=[m.p(-1)+B(0,m.e) for m in models]
        xo=1+h
        z1,v1,w1=lift([p-h*q for p,q in zip(flat(a),R)])
        ext=flat([1/(z1*xo),v1*xo,w1*xo*xo])
        y=[p+h*q for p,q in zip(flat(a),Y)]
        x=1-h
        while x>B(5)/8:
            h=-min((1-x)/4,x-B(5)/8)
            y,_=forward(y,x,h,lambda t,v:C.regular(t,v,None),n,'interior')
            x+=h
        I=inner() if tangent!=2 else [B(0)]*6
        F=[v-w for v,w in zip(I,y)]
        # autonomous continuation with affine origin shifted to 1
        x=B(1)
        while True:
            h=min((x-1+B(1)/64)/4,B(1)/16) if x<2 else B(1)/8 if x<5 else B(1)/32
            last=x+h>=end
            if last:h=end-x
            ext,_=forward(ext,x,h,lambda t,v:[a*t for a in exterior(v)],n,'exterior')
            if last:break
            x+=h
        e=lift(ext)
        f=exterior(e)
        if tangent is not None:return F[3:]+[e[0].b,f[0].b]
        a0=exterior([Pair(p,q) for p,q in zip(e,f)])[0].b
        return F+[e[0]+1,f[0]],[B(0)]*3+[f[0],a0]
    finally:eos(B(1)/3)
def system(d,n,valid):
    f,last=residual(d,n,None,valid)
    cols=[residual(d,n,j,valid) for j in range(4)]
    return Mat(5,1,f),Mat(cols+[last]).transpose()
if __name__=='__main__':
    d=list(map(B,['.2385','.080','-.14148','.010485','7.0']))
    for n in [12,14,18,24,36,55,80]:
        f,J=system(d,n,False)
        print(n,[a.str(6) for a in f.entries()],flush=True)
        d=[(a-b).mid() for a,b in zip(d,J.solve(f).entries())]
        print([a.str(100,radius=False) for a in d],flush=True)

def certify(data):
    X=[a+B(0,'1e-46') for a in data]
    f=Mat(5,1,residual(data,79,None,True)[0])
    print("visibility residual",[v.str(6) for v in f.entries()],flush=True)
    _,J=system(X,43,True)
    J0=Mat([r[:3] for r in J.tolist()[:3]])
    dk=J0.solve(Mat(3,1,[-J[i,3] for i in range(3)]))
    speed=J[3,3]+sum(dk[i,0]*J[3,i] for i in range(3))
    print('min curvature',J[4,4].str(8),'dQmin/dk',speed.str(9),flush=True)
    assert J[4,4]>0 and speed>0
    root=[a-b for a,b in zip(data,J.solve(f).entries())]
    print('visibility image',[a.str(61) for a in root],flush=True)
    assert all(v.contains_interior(w.union(t)) for v,w,t in zip(X,root,data))
    return root
seed=['0.2384577500253993453220768130472828045653166784372026023073575426122640666354756083632094669460399483', '0.08119526677242945633306764672583383656502330633748194072731450035338257802533955978120112321234129918', '-0.1413668958645533142568891644975413502633502537726171127100670563849121779750409678192490243936997913', '0.01048512535580815492329257160074996316723411661553780136536041865192139497409918959942031092061171884', '7.243706828251146310125526870791269434010214326811713571887377412580505239909988419182897281272257756']
