"""Exploratory exact Sturm counts, rational near-cusp labels."""
if not __debug__: raise RuntimeError("remove -O")
import sympy as s

Q=s.Symbol("Q")
def counts(a,E,L,q):
    w=1-E**2
    A=a*a*w
    x=L*L+A
    J=x+Q
    C=(L-a*E)**2+Q
    I=s.expand(J**2-12*C+12*A*Q)
    B=s.expand(J**3-18*J*C-36*J*A*Q+54*w*C**2+54*a*a*Q)
    Z=s.expand(I**3-B**2)
    K=s.expand(2*I*B.diff(Q)-3*B*I.diff(Q))
    dr=Z*K
    P=s.expand(Z.diff(Q)*K-Z*K.diff(Q))
    V=s.cancel(((36*I.diff(Q,2)*I-45*I.diff(Q)**2)*dr+36*I.diff(Q)*I*P-5*K**3)/(144*I**2))
    t=Q*(x-Q)*(J**2-4*A*Q)
    p=4*A*Q**2-8*A*Q*x-2*Q**3+Q**2*x+4*Q*x**2+x**3
    v=(-A*Q-3*A*x-Q**2+3*Q*x+2*x**2)/4
    b=s.expand(P*t-p*dr)
    c=s.expand(V*t-v*dr)
    n=s.cancel((c.diff(Q)*b-c*b.diff(Q)-c*c+b*(p*V-v*P))/(K*(Q-x)))
    R=lambda r:-w*r**4+2*r**3-J*r*r+2*C*r-a*a*Q
    r=s.Symbol("r")
    iso=s.intervals(R(r).subs(Q,q),eps=s.Rational('1e-22'))
    assert len(iso)==4 and iso[1][0][1]<s.Rational(4,3) and iso[2][0][0]>1 and q<x
    candidates=[(0,0),(x,x)]+[z for z,m in s.intervals(Z,eps=s.Rational('1e-35'))]
    h=s.solve(R(s.Rational(4,3)),Q)[0]
    g,m,u=[i[0][0] for i in iso[1:]]
    assert g>1 and (g-1)**2>1-a*a and E*(m*m+a*a)>a*L and u>s.Rational(4,3)
    if h<q and R(r).diff(r).subs({Q:h,r:s.Rational(4,3)})<0:candidates.append((h,h))
    assert all(not c<=q<=d for c,d in candidates)
    ll,l=max(z for z in candidates if z[1]<q)
    u,uu=min(z for z in candidates if z[0]>q)
    assert 0<q and not s.Poly(Z,Q).count_roots(l+(q-l)/10**60,u-(u-q)/10**60)
    def count(f):
        # signed Sturm remainders with positive rescaling to primitive integers
        a=s.Poly(f,Q,domain=s.QQ).clear_denoms(convert=True)[1].primitive()[1]
        assert a.eval(ll)*a.eval(l)*a.eval(u)*a.eval(uu)!=0
        seq=[a,a.diff()]
        while seq[-1].degree()>0:
            a,b=seq[-2:]
            scale=b.LC()**(a.degree()-b.degree()+1)
            rem=-s.sign(scale)*a.prem(b).primitive()[1]
            assert rem
            seq.append(rem)
        def variation(r):
            signs=[s.sign(h.eval(r)) for h in seq if h.eval(r)!=0]
            return sum(x!=y for x,y in zip(signs,signs[1:]))
        assert variation(ll)==variation(l) and variation(u)==variation(uu)
        return variation(l)-variation(u)
    return count(b),count(n)
if __name__=="__main__":
    labels="""0.9975716763776175 0.999999 2.1197860307966976 0.001999994000003
0.9981808924467658 0.965 2.0259853636670373 0.12555725
0.998692086667225 0.999999 2.082892971421041 0.27999916000042
0.9985433930451507 0.79 1.6392241262041127 0.17446000000000003
0.9993315281497218 0.975 2.0035207647507876 0.50000625
0.9994452525821644 0.88 1.8003764808454439 0.436656
0.9995576804691622 0.845 1.7224479085537896 0.4454092500000001
0.9997195265515533 0.86 1.74538717410173 0.54846
0.9998572627729332 0.93 1.879443689193386 0.813297
0.9995472666002856 0.734 1.4903630791780567 0.34511008000000004
0.9999205598618781 0.84 1.6909788157744436 0.692416
0.9997791559195331 0.733 1.4796793394398893 0.40995088999999996
0.9999847268316447 0.93 1.8648474979318166 1.164131
0.9999888157715812 0.84 1.6831778266389974 0.871104
0.9999918309857863 0.79 1.582145529003865 0.724009
0.9999969772425499 0.78 1.5610717946532837 0.7261759999999999
0.9999997029880975 0.815 1.630279600011473 0.9231877499999999
0.9999999963392949 0.91 1.8200203843203984 1.454614"""
    for line in labels.splitlines():
        print(line,counts(*map(s.Rational,line.split())),flush=True)
