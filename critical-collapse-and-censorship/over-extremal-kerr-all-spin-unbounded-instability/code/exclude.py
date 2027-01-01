"""Extremal interior. Angular gap and uniform exclusion on a closed cover."""
from wind import *
def verify(s,m,J):
    P=R.pi()
    records=[]
    tries=0
    def cell(left,right,bot,top,level):
        nonlocal tries
        def divide(why):
            assert level<10,(s,m,left,bot,why)
            x=(left+right)/2;y=(bot+top)/2
            for l,h in [(left,x),(x,right)]:
                for a,b in [(bot,y),(y,top)]:cell(l,h,a,b,level+1)
        if level<3:return divide('initial')
        tries+=1
        W=C(left.union(right),bot.union(top));w=complex(W)
        rad=up(abs(W-C(w)))
        n=16 if abs(w)<4.5 else 19
        z,b,err,M,t=hull(w,rad,s,m,n)
        radj=[err[i]+abs(b[i])*rad+sum(M[i]) for i in range(n)]
        upper=max((z[i].real+radj[i]).upper() for i in range(J))
        low=[(z[i].real-radj[i]).lower() for i in range(J,n)]+[(t-sum(M[-1])).lower()]
        if not min(low)>upper:return divide('gap')
        K=2*W-m
        if not (abs(K)>0 and abs(W)>0):return divide('pole')
        # Both asymptotic rays are in the decay sectors.
        t0=(K.arg()-P/2).mid();t1=(P/2-W.arg()).mid()
        if not ((K*(-I*t0).exp()).imag>0 and (W*(I*t1).exp()).imag>0):return divide('ray')
        if not (abs(t0)<P/2 and abs(t1)<P/2):return divide('direction')
        scale=(abs(C(2*w-m))/abs(C(w))).sqrt().mid()
        assert scale>0
        base=R(1)/4+W*W-2*m*W-s*s-4*I*s*W
        ybound=abs((W*W).imag)+2*s*abs(W.imag)
        margin=[]
        def test(length):
            slope=(t1-t0)/(2*length)
            lim=min([(low[j]-slope*z[J+j].imag-abs(slope)*radj[J+j]).lower()
                     for j in range(n-J)]+[(low[-1]-abs(slope)*ybound).lower()])
            def val(a,b,region,depth):
                t=a.union(b)
                theta=t0 if region<0 else t1 if region>0 else t0+slope*(t+length)
                x=-scale*(t+I*theta).exp()
                q=base-4*I*s*W*x-(W*x+2*W-I*s+K/x)**2
                h=q.real+min(low) if region else q.real-slope*q.imag+lim
                if h>0:
                    margin.append(h.lower());return True
                if depth>=9:return False
                mid=(a+b)/2
                return val(a,mid,region,depth+1) and val(mid,b,region,depth+1)
            for region,a,b in [(0,-length,length),(-1,R(-5),-length),(1,length,R(5))]:
                if not val(a,b,region,0):return False
            return True
        # Infinite ends. Multiply by rho^2 at the left, rho^-2 at the right.
        for side in (-1,1):
            t=t0 if side<0 else t1
            q=(I*t).exp()
            b=R(-5).exp()*(scale if side<0 else 1/scale)
            h=R(0).union(b)
            A=-K/q-W*q*h*h if side<0 else -W*q-K/q*h*h
            B=(base+min(low))*h*h+4*I*s*W*q*(h**3 if side<0 else h)
            Z=(B-(A+(2*W-I*s)*h)**2).real
            if not Z>0:return divide('ray positivity')
            margin.append(Z.lower())
        for length in (R(1),R(3)/2,R(3)/4,R(2),R(1)/2):
            if test(length):
                records.append((level,float(min(low)-upper),float(min(margin)),float(length)))
                return
        return divide('bend')
    cell(R(-2),R(5),R(1)/10,R(21)/5,0)
    assert sum(4**(10-t[0]) for t in records)==4**10
    return dict(s=s,m=m,J=J,cells=len(records),trials=tries,max_depth=max(t[0] for t in records),
                gap=min(t[1] for t in records),scaled_min=min(t[2] for t in records))
if __name__=='__main__':
    ctx.prec=int(sys.argv[1])
    for key in sys.argv[2:]:
        print('begin',key,time.time(),flush=True)
        a=verify(*map(int,key),7)
        print(a,time.time(),flush=True)
        emit('tail'+key+'_'+sys.argv[1],[a])
