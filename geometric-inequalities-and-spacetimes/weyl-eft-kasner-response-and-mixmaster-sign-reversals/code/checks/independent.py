"""Fresh point evaluation. Compare Cartan forms with archived monomials,
use acceleration and energy tables for Kasner and the GR transition."""
import random,json,platform,flint
from flint import fmpq as Q,arb,ctx
from cartan import dot,cartan,require
ctx.threads=1
def read(p):
    with open('evidence/'+p+'.json') as f:return json.load(f)
def prepare(table):
    return [(Q(row[-1]),tuple((i,e) for i,e in enumerate([*map(int,s.split(',')),*row[:-1]]) if e))
            for s,rows in table.items() for row in rows]
def evaluate(table,args):
    powers=[[one]+[z**j for j in range(1,9)] for z in args]
    out=zero
    for c,ee in table:
        m=cast(c)
        for i,j in ee:
            if not args[i]:break
            m=m*powers[i][j]
        else: out+=m
    return out
ops=('J','X2','Y2')
A=read('walls'); F=read('forces')
act=[prepare(A[o]) for o in ops]
energy=[prepare(F[o]['energy']) for o in ops]
acc=[[prepare(F[o]['s'+str(j)]) for j in (1,2,3)] for o in ops[:2]]
def eq(a,b):
    global count,worst
    delta=a-b
    if bits:
        require(delta.contains(0) and abs(delta)<arb(2)**(70-bits),count,delta)
        worst=max(worst,float(delta.rad()))
    else:require(delta==0,count,delta)
    count+=1
def H(x,v):return [evaluate(t,x+v) for t in energy]
print('linux-a',flint.__version__,ctx.threads)
for bits in (0,256,512):
    cast=arb if bits else Q
    if bits:ctx.prec=bits
    zero,one=cast(0),cast(1)
    count=0;worst=0
    rng=random.Random(243017)
    for i in range(24):
        jet=[cast(Q(rng.randrange(-23,24),rng.randrange(9,40))) for _ in range(9)]
        if i==0:jet[3:]=[zero]*6
        if i==1:jet[:6]=[zero]*6
        if i==2:jet[7:]=[zero]*2
        args=jet[6:]+jet[:6]
        sc,X,Y,J=cartan(args[:3],args[3:6],args[6:])
        for t,b in zip(act,[J,X**2,Y**2]):eq(evaluate(t,args),b)
    require(count==72)
    us=[Q(i,32) for i in range(32,193)]+[1+Q(1,10**i) for i in range(1,9)]+[Q(10**i) for i in range(1,7)]
    for q in us:
        u=cast(q); D=1+u*(1+u)
        p=[-u/D,(u+1)/D,u*(u+1)/D]
        z=-p[0]*p[1]*p[2]
        sc,X,Y,J=cartan([zero]*3,p,[zero]*3)
        eq(X,16*z);eq(J,48*z**2);eq(Y,0);eq(sc,0)
        t=[(u*u-1)/D**2,-u*(u+2)/D**2,(1+2*u)/D**2]
        B=u**3*(u-1)*(u+1)**3*(u+2)*(2*u+1)/D**5
        for i,k in enumerate([4,6]):
            rho=evaluate(energy[i],[zero]*3+p)/2
            s=[evaluate(l,[zero]*3+p) for l in acc[i]]
            g=sum(s)/(1-k)
            h=[(a*g-b)/k for a,b in zip(p,s)]
            P=[a+rho-sum(s) for a in s]
            eq(rho,[-8*z*(4-15*z),-1408*z*z][i]);eq(g,[16*z*(2-9*z)/3,1152*z*z/5][i])
            eq(sum(P)-rho,(2-k)*[J,X*X][i]/2)
            eq(dot(p,P),(k+1)*rho);eq(dot(p,h),g-rho)
            eq(dot(t,h),[24,-256][i]*B*dot(t,t))
            require(rho<0 and g>0 and (q==1 or (-1)**i*dot(t,h)>0))
            if i:require(all(a*b>0 for a,b in zip(p,h)))
    require(count==2872)
    print(bits,'frame and Kasner',count,worst)
    count=0;worst=0
    for i in range(129):
        h=cast(Q(i,128))
        for sign in (-1,1):
            t=sign*(1-h*h)/(1+h*h)
            a=2*t
            _,X,Y=H([8*h/(1+h*h),zero,zero],[a,1-a,4-a])
            W=((((1280*t-3424)*t+2560)*t+528)*t-1420)*t+465
            eq(X+Y,W*36864)
    for j in range(8,89):
        u=cast(Q(j,8)); m=u*u+1/u**2
        J,X,Y=H([2*u,zero,zero],[zero,one,u*u])
        eq(J,16*u**6*(4*m*m-15*m+2));eq(X,256*u**8*(-3*m*m+14*m+56));eq(Y,256*u**8*(41*m+26))
    ix=H([4*one,one/100,one/100],[zero,one,99*one/25])
    for a,b in zip(ix,[Q(2223478308876,244140625),Q(622628534025436176,152587890625),Q(1956623914071895104,152587890625)]):
        eq(a,cast(b));require(a>0)
    require(count==504)
    print(bits,'turn',count,worst,'PASS 3376')
