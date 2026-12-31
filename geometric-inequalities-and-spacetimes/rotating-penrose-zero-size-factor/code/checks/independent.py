if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
"""Remote-only. Fresh interval proof by monotone rectangles. Reads only the nine tables."""
from flint import arb as B, fmpq as Q, ctx
import socket
ctx.threads=1
ctx.prec=192
print(socket.gethostname(),ctx.prec,'bits; cutoff-free monotone rectangle test')
def check(name,jm,cm):
    head,x,p=[list(map(int,l.split())) for l in TABLES[name].splitlines()]
    j,c,hn,n=head
    assert (j,c)==(jm*10**6,cm*10**5) and hn>0
    assert len(x)==n+1 and len(p)==n and p[0]==x[0]==0 and x[n]==30*10**9
    assert all(l<r for l,r in zip(x,x[1:])) and min(p)>=0
    x=[Q(t,10**9) for t in x]; p=[Q(t,10**9) for t in p]
    j=Q(jm,1000); c=Q(cm,10000)
    # Right heights via a telescoping sum of log differences.
    h=[B(Q(hn,10**9)) for _ in p]
    logs=[None]+[B(v).log() for v in x[1:]]
    for i in range(n-1,0,-1): h[i-1]=h[i]+p[i]*(logs[i+1]-logs[i])
    assert all(16*hh*hh+2*hh/(j*j)>u*u for hh,u in zip(h,p))
    cases=[(B(j*j),c)]
    if name=='new':
        cases=[(B(0),c)]
        assert max(p)<Q(47,100) and 107**2*47<14*400*100
        slope=B(2).sqrt()*Q(107,100)*sum(B(q**3).sqrt()*(b-a) for q,a,b in zip(p,x,x[1:]))
        S=(2*h[0]+3*c/2).sqrt()
        loss=4*S*slope/7
        print('s',S,'Lambda',slope,'4sLambda/7',loss)
        assert S>Q(13857,10000) and slope<Q(30716,100000) and S>slope/4 and loss<Q(245,1000)
    if name=='timed':
        targets=[6332,6314,6293,6270,6246,6220,6193,6163,6116,6068]
        assert Q(sum(targets),100000)==Q(62215,100000)>c
        cases=[(j**2*B(Q(k,10)**4).root(3),Q(v,10000)) for k,v in enumerate(targets,1)]
    rows=[]
    for u,t in cases:
        vals=[2*q*(1-2*u*q/(1+8*u*hh)) for q,hh in zip(p,h)]
        assert all(w>=0 for w in vals)
        rows.append(([w.sqrt() for w in vals],(2*h[0]+3*t/2).sqrt()))
    # Integrate backwards from F. Cap area is integral from x to F.
    def moment(F):
        b=B(F)
        cap=[b*B.pi()/4]
        for y in x[1:]:
            if y>=F:
                cap.append(B(0))
                break
            cap.append((b*B(y/F).acos()-y*B(1-(y/F)**2).sqrt())/2)
        widths=[l-r for l,r in zip(cap,cap[1:])]
        return [sum(a*b for a,b in zip(widths,v))-s for v,s in rows]
    # The integral to min(F,30) increases with F. For F in [l,r],
    # use its value at l plus 1/r. No concavity or floating decisions.
    lo=Q(2,3); hi=Q(30)
    assert all(1/lo>s for v,s in rows)
    tail=moment(hi)
    assert all(a>0 for a in tail)
    stack=[(lo,hi,moment(lo))]
    count=0; margin=B(10)
    while stack:
        l,r,left=stack.pop()
        if all(v+1/r>0 for v in left):
            count+=1
            for v in left:
                if (v+1/r).lower()<margin: margin=(v+1/r).lower()
        else:
            assert r-l>Q(1,10**14),(name,l,r,left)
            m=(l+r)/2
            stack.extend([(l,m,left),(m,r,moment(m))])
    print(name,'tests',len(rows),'boxes',count,'inner margin',margin.str(12),'right margins',*[s.str(9) for s in tail],flush=True)
for i,(jm,cm) in enumerate([(100,5810),(150,5770),(200,5730),(250,5675),(305,5605),(500,5330),(500,5801),(500,6401),(316,6220)]):
    check('legacy'+str(i) if i<6 else ['full','new','timed'][i-6],jm,cm)
print('Independent whole-axis proof PASS')
