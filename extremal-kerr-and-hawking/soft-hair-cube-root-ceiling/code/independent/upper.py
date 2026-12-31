"""Fresh ball sums from log endpoints and the marked record formulas. No imported logs."""
from flint import ctx,arb as R
from functools import lru_cache
ctx.prec=168
pi=R.pi()
eta=R('1.00001')
r,p,h,c=map(R,('.342','.354','113.5','16.25'))
def geo(n):return (1+n).log()+n*(1+1/n).log()
def params(variant):
    if variant==4:return [(R('.29')*11/12**(i+1),92*256**i,R('2.5')*4**i) for i in range(13)]
    return [(R('.01545')/14**i,72000*256**i,R(17)*4**i) for i in range(13)]
def record(variant,denom):
    ans=R('1e-10')
    rows=params(variant)
    if variant==5:rows.append((r,h,c))
    for rate,k,n in rows:
        cnt=eta*n*geo(rate/(eta*n)) if rate==r or (variant==5 and k==h) else rate*(1+(eta*n/rate).log()+rate/(2*n))
        ans+=cnt+rate*((1+eta*pi*k/(denom*n)).log()+R('1e-10'))
    return ans
def integrate(variant):
    aux=params(variant)
    bins=2048
    E=R(0)
    # Store w in disjoint groups by number of active tangents, no running prefix fit.
    groups=[[R(0) for i in range(3)] for j in range(26)]
    for i in range(-32*bins,62*bins):
        bot=(R(i)/bins).exp(); top=(R(i+1)/bins).exp()
        freq=eta*top
        D=sum(rate*(-freq/blur).exp() for rate,blur,_ in aux if freq<160*blur)
        if variant==5:
            e=(-freq/h).exp() if freq<160*h else R(0)
            z=freq*pi/(6*c)
            Z=1-p*e*max(R(0),1-z)**2
            assert Z>0
            D+=r*e/Z
        assert D>0
        v=eta/((pi*bot)**2*D)
        n=((1+4*v).sqrt()-1)/2
        assert n>0
        E+=(top-bot)*geo(n)
        if variant==5 and z<8:
            count=min(25,int(float(8/z))) if z>R('.32') else 25
            assert z*count<8 and (count==25 or z*(count+1)>8)
            weight=(top-bot)*v*(1+1/n).log()/(1+2*n)*e**2/(D*Z**2)
            for k in range(3):groups[count][k]+=weight*z**k
    print({5:'coupled',4:'poisson'}[variant],'bins',94*bins,'E',E)
    if variant==4:
        return E+70*R(-32).exp()+R('1.1e-8')
    lines=[]
    for j in range(1,26):
        a=R(j)/8
        m,b,d=[sum(col) for col in zip(*groups[j:])]
        A,B=m-a*a*d,2*(b-a*d)
        assert B>0
        lines.append((A,B))
        print(j,A.str(33),B.str(33))
    price=lines[7][0]-lines[7][1]
    @lru_cache(None)
    def kernel(t):return max([R(0)]+[A-B*t for A,B in lines])
    @lru_cache(None)
    def charge(y):return -y.log()-(1-y)*(1-y).log()/y if y<1 else R(0)
    def tree(goal):
        # integer dyadic coordinates converted to exact doubles at these depths
        stack=[(x,y,0,3,mode,0) for mode,(x,y) in enumerate([(0,1),(R('.82'),R('.82')),(R(1),R(1))])]
        nodes=depth=leaves=0
        minslack=R(100)
        while stack:
            x,y,t,u,mode,d=stack.pop()
            nodes+=1;depth=max(d,depth)
            bound=(charge(R(y)) if not mode else R('2.77')*(1-x))+x*kernel(R(u))+R('.204')*(t-1)
            if bound>goal:
                leaves+=1;minslack=min(minslack,bound-goal)
                continue
            if d>=40:
                print('REJECT',goal,'unresolved at depth 40',x,y,t,u,'bound',bound)
                return False
            if not mode and u-t<10*(y-x):
                mid=(x+y)/2
                stack.extend([(x,mid,t,u,mode,d+1),(mid,y,t,u,mode,d+1)])
            else:
                mid=(t+u)/2
                stack.extend([(x,y,t,mid,mode,d+1),(x,y,mid,u,mode,d+1)])
        print('tree nodes leaves depth',nodes,leaves,depth,'min leaf slack',minslack)
        return (nodes,leaves,depth)
    assert tree(R('3.068'))==(85393,42698,24)
    assert not tree(R('3.070'))
    a=R('.355')
    value=-a.log()-(1-a)*(1-a).log()/a+a*price
    assert value<R('3.070')
    print("REJECT 3.070 at x=.355 t=1, actual dual value",value)
    net=r*(R('3.068')-p*price)
    print('price',price,'net',net)
    return E-net+R('2e-8')
if __name__=='__main__':
    for variant in (5,4):
        cost=record(variant,3)
        total=cost+integrate(variant)
        print('record',cost,'total',total)
        assert total<R('4.654609' if variant==5 else '5.521055')
        assert cost-record(variant,6)>R('.19')
