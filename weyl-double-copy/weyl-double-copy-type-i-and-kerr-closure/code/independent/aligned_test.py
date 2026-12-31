from rat import *
def test(G,ops):
 k,q,A=G[:3]; rate=ops[0][:2]; O=asF(0)
 def check(p):
    assert p and not any(p.degrees()[2:])
    # Simultaneously rule out invariant curves via the reduced divisor.
    red=prod((f for f,d in p.factor()[1]),start=asF(1).a)
    g=red.gcd(F(red).diff(rate).a)
    print('planar squarefree degree',red.total_degree(),'term multiplicities',[(len(y),d) for y,d in p.factor()[1]],'Lie gcd',g)
    assert not (k*k-1).a%g  # k=+1 impossible, k=-1 gives m=0
 def specialise(a,extra):
    at=[k,q,a,O,O,a]+G[6:]
    r=[x[2].sub(at) for x in ops]
    eqs=[f.sub(at) for x in ops for f in [x[3],x[4],x[5]-x[2]]]+[r[1],r[2],r[0]-r[3]]
    if extra:eqs.append(r[0]-a.diff(rate))
    sol,res=reduce_rows(eqs,G,range(6,11))
    assert len(sol)==5 and res
    f=min(res,key=lambda v:len(v.a))
    print('remaining',len(res),'numerator sizes',[len(e.a) for e in res])
    if extra:
        check(f.a)
        for z in sol.values():check(z.b)
    else:
        assert len(f.a)==71 and len(f.a.factor()[1])==1
        dA=substitute_linear(r[0],sol,G)
        print('rate denominator',dA.b.factor())
        check(f.a.resultant(F(f.a).diff(rate+[dA]).a,2))
 specialise(A,False)
 specialise(-asF(1)/4,True)
 specialise(-k*q/6,True)
 for v in [2*k*q-3,12*k*q-4*q*q-9,q,k-1,k+1]:check(v.a)
 print('dependent-gradient exclusion complete')
