if not __debug__: raise SystemExit(90)
"""Supplemental replay of the exact source draws. No floating logarithms."""
import runpy,sys
def original():
    sys.argv=['onshell.py','helpers']
    return runpy.run_path('onshell.py')
def degree(lib,soft,sign,a,b,pair,r):
    # Both hard lambda and hard lambda-tilde have t-exponents +/-1 because
    # det(t*a, t*a+b/t)=det(a,b). Total hard slots <= 8+4r and even.
    # Multiply by P^(4+2r), P=t^2, then interpolate an ordinary polynomial.
    Q=lib['Q']; D=4+2*r
    def value(t):
        k=lib['kin'](*sign,soft,lib['sc'](t,a),[t*x+y/t for x,y in zip(a,b)])
        return lib['bose'](pair,k)
    nodes=[Q(j)**2 for j in range(1,2*D+2)]
    y=[x**D*value(Q(j)) for j,x in enumerate(nodes,1)]
    print("SAMPLE",total+1,*[v/x**D for v,x in zip(y,nodes)],value(Q(2)**40),file=values)
    c=[y[0]]
    for d in range(1,len(nodes)):
        y=[(v-u)/(nodes[i+d]-nodes[i]) for i,(u,v) in enumerate(zip(y,y[1:]))]
        c.append(y[0])
    t=Q(2)**40; x=t*t
    z=Q(0)
    for k,j in reversed(list(zip(c,nodes))): z=k+(x-j)*z
    assert z==x**D*value(t)
    if not z:
        assert not any(c), 'sampling lost a nonzero polynomial'
        return None
    return max(j for j,v in enumerate(c) if v)-D
lib=original()
sp=lib['sp']; F=lib['wF']; Fb=lib['wFb']; G=lib['wG']
values=open("../interpolation.txt","w")
total=0; nonzero=0
for mode,R,draws,degs in [('mixed',3,[32,58,43],[[4],[5],[5,6]]),('chiral',4,[89,32,72,69],[[4],[4],[4,6],[6]])]:
    for r in range(R):
        a,b=sp(),sp()
        if mode=='mixed': soft=[F(),Fb()]; sign=(-1,1); target=8
        else: soft=[G(),G()]; sign=(-1,-1); target=6
        powers=[]
        for n in range(1,draws[r]+1):
            d=degree(lib,soft,sign,a,b,lib['matching'](4,r),r)
            total+=1
            if d is not None: powers.append(d)
            if len(powers)==target: break
        assert n==draws[r] and len(powers)==target and sorted(set(powers))==degs[r]
        nonzero+=len(powers)
        print(mode,r,'draws',n,'nonzero degrees',powers)
lib=original()
sp=lib['sp']; F=lib['wFu']; Fb=lib['wFb']; G=lib['wG']
def H(): return lib['Leg'](sp(),sp(),1)
cases=[((-1,-1),[F(),F(),F()],[G(),G(),G()],9),
       ((-1,1),[F(),Fb(),Fb()],[G(),H(),H()],10),
       ((-1,1),[F(),F(),Fb()],[G(),G(),H()],14)]
for sign,pp,cr,draw in cases:
    fixed=lib['kin'](*sign,pp)
    a,b=sp(),sp(); powers=[]
    for n in range(1,draw+1):
        m=lib['matching'](5,0)
        d=degree(lib,cr,sign,a,b,m,0)
        total+=1
        assert lib['bose'](m,fixed)==0
        if d is not None: powers.append(d)
        if len(powers)==4: break
    assert n==draw and powers==[4]*4
    nonzero+=len(powers)
    print('five',sign,'draws',n,'nonzero degrees',powers,'one-wave zero')
assert (total,nonzero)==(428,60)
print('EXACT GROWTH PASS',total,nonzero)
values.close()
