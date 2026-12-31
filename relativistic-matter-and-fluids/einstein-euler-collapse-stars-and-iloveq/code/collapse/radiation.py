from shoot import *

ctx.prec=650
y=[B(a).mid() for a in ['0.8086689563184428294767865472184648204797877604668440223138121814982359545668381524367924728041774910', '5.820980131635416401067082557979200305857298994828043566595969733798269522744263703409249840991349013', '0.1124394013880983362237630276031351166553144329351503727933942411103425934995840838704189928999025985']]
def background(y,n,rad):
    z,u,s=y
    p=integrate(centre(z,u),False,n,None,True)
    q=integrate(sonic(s),True,n,None,True)
    f=Mat(3,1,[a-b for a,b in zip(p,q)])
    print('residual', [a.str(6) for a in f.entries()],flush=True)
    X=[a+B(0,rad) for a in y]
    _,j=bg(X,60,True)
    print('J', [a.str(9) for a in j.entries()],flush=True)
    out=[a-b for a,b in zip(y,j.solve(f).entries())]
    print('image', [a.str(128) for a in out],flush=True)
    assert all(v.contains_interior(w.union(t)) for v,w,t in zip(X,out,y))
    return out
if __name__=='__main__':background(y,142,'1e-74')

def spectrum(Y,damped=False):
    m=B('2.810552548827147555808200835860600700151836568628114694397').mid()
    eps=B('2e-50')
    if damped:
        m=B('-1.5456213651726101698378111077426307890477474757951960974817883122794').mid()
        eps=B('2e-37')
    X=m+B(0,eps)
    for l in [None,X]:
        sonic0,sl=sonic(Y[2],l)
        J=jac(lambda t,v:sonic_rhs(t,v,sonic0,l),B(0),sl)
        assert all(a>0 for a in J.charpoly()(P([1,1])).coeffs())
        idx=len(sl)-3
        exponent=sum(J[i,i]+1 for i in range(idx,idx+3))
        print("sonic acoustic index",exponent.str(30),flush=True)
        assert 1<exponent<2 if damped and l is not None else exponent<0
        if l is not None:
            v=Y[2]
            gauge=((-sl[0]+(1-X)*sonic0[0])*(1-c*v)+(v-sl[1])*(1-c*sonic0[0]))
            assert not gauge.contains(0) and all(a.is_finite() for a in sl)
    ends=[m-eps,m+eps]
    for i,L in enumerate(ends):
        h=mode(Y,L,88,True)
        print('shooting endpoint',L.str(55),'det',h.str(15),flush=True)
        assert h<0 if i==int(damped) else h>0
    if damped:print('decaying lambda',X.str(50))
    else:print('lambda',X.str(55),'reciprocal',(1/X).str(55))
