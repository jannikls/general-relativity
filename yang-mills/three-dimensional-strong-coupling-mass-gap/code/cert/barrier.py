"""Optimistic lower costs for this particular packet test, even with zero long tails."""
from joint import inputs,joints,Q,Counter
from controls import powers

def barrier(lower):
    prof,W,_,_=inputs()
    def short_cost(idx):
        poly=Counter()
        for e in prof[idx]:
            N,L,J,S=joints()[e]
            def ratio(k):return (lower/Q(109,100))**(k-4) if k>=10 else 1
            for k,n in N.items():poly[k]+=2*n*ratio(k)
            for k,n in J.items():poly[k]+=2*n*ratio(k)
            for k in range(14,27,2):poly[k]+=2*W[*e,k]
            # Allow the entire repeated-square discount, even for the child.
            poly[8]-=10*Q(218,300)**4*L[4]
        assert poly[6]==16 and poly[8]==0 and min(poly.values())>=0
        return poly
    A=short_cost(3)
    B=short_cost(12)
    factor=1-(1-(lower/2)**2)/4
    def small(t):
        f={i:t**i for i in range(6,27,2)}
        a=sum(w*f[k] for k,w in A.items())
        d=factor*sum(w*f[k] for k,w in B.items())
        x=max(a,(a+d)/(1+d))
        return x/2+(a/2-4*f[6])*(1+a+a*a/2)/3
    target=Q(363 if lower>1 else 366,1000)
    # Below target this is trivial. On each cell use the left endpoint
    # for the lower bound on the exponent and the right for the step.
    M=10000
    cap=0
    for i in range(3630,6000):
        x=small(Q(i,M))
        y=Q(i+1,M)/(1+x+x*x/2+x**3/6+x**4/24)
        cap=max(cap,y)
    assert cap<Q('0.362530' if lower>1 else '0.365892')<target
    assert 2/(A[26]*Q(3,5)**25)<target
    raw,e=powers(2,Q(8,5),55)
    u=raw[1,0]/(2*(raw[0,0]+e))
    low=u if lower>1 else Q(40,109)
    assert target<low and u>Q('0.36316')
    print('Packet cost barrier at 1.60 OK',lower,float(cap),float(low),flush=True)
def check_barriers():
    for q in (Q(109,100),Q(1)):barrier(q)
if __name__=='__main__':check_barriers()
