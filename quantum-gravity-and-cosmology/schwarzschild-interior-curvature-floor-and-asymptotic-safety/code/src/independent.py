"""Decimal point checks, without FLINT or any submitted numerical routine.
Input is the supplied data's six-parameter shooting record. Never reads the target tables."""
from decimal import Decimal as D,getcontext,localcontext
from math import comb
from pathlib import Path
import re,sys,json
getcontext().prec=191
getcontext().Emin=-5000000
getcontext().Emax=5000000
Z=D(0)
O=D(1)
def pi_agm():
    u,v,s,w=O,(O/2).sqrt(),O/4,O
    for _ in range(10):
        b=(u+v)/2
        s-=w*(u-b)**2
        u,v,w=b,(u*v).sqrt(),2*w
    return (u+v)**2/(4*s)
pi=pi_agm()
rows={}
def put(key,val,unit='verify'):
    assert (unit,key) not in rows
    rows[unit,key]=val
    print('POINT',unit,key,val)
def poly(a,z):
    y=Z
    for c in reversed(a): y=y*z+c
    return y
def prod(a,b,n):
    return sum((a[j]*b[n-j] for j in range(max(0,n+1-len(b)),min(n+1,len(a)))),Z)
def solve(x,f,df):
    for _ in range(14):
        y=x-f(x)/df(x)
        if abs(x-y)<D('1e-176'):return y
        x=y
    raise ArithmeticError(x)
def geometry():
    # r0=H=1. Direct areal-radius expansion of f=b, solve for f'' from
    # (r^2 f'')^2 + 4(r f')^2 + 4 f^2 = 24 r^4. No log-radius ODE.
    def expansion(r,b,d):
        f=[b,d]; a=[d]; R=[r,O]; rr=[r*r,2*r,O]
        da=[r*d]; dd=[-(24*r**4-4*(r*d)**2-4*b*b).sqrt()]
        accel=[dd[0]/rr[0]]
        for j in range(1,111):
            a.append(accel[-1]/j)
            f.append(a[-1]/(j+1))
            da.append(prod(R,a,j))
            dd.append((24*prod(rr,rr,j)-4*prod(da,da,j)-4*prod(f,f,j)-prod(dd,dd,j))/(2*dd[0]))
            accel.append((dd[-1]-prod(rr,accel,j))/rr[0])
        return f,a,accel
    with localcontext() as ctx:
        ctx.prec=105
        r,b,d=O,O,2*O
        step=D('.002')
        for n in range(15,136,15):
            finish=(D(n)/256).exp()
            while r<finish:
                f,a,_=expansion(r,b,d)
                h=min(finish-r,step)
                b,d=poly(f,h),poly(a,h)
                r+=h
                step=min(D('.035'),step*D('1.19'))
            put('u'+str(n),b/r**2)
            put('v'+str(n),d/r)
        f,a,c=expansion(r,b,d)
        h=Z
        for _ in range(9):
            h-=(poly(f,h)+(r+h)*poly(a,h))/(2*poly(a,h)+(r+h)*poly(c,h))
        r+=h
        amp=poly(f,h)/r**2
        assert abs(amp+poly(a,h)/r)<D('1e-90')
        cost=24*(2/amp)**2
        for name,val in dict(tau=r.ln(),U=amp,Kmin=cost,Rmin=cost**(O/6),Rcore_div_R=1/r,Kboost=cost/48).items():put(name,val)
        print('EXTREMAL',cost,cost**(O/6),r.ln())
    put('sectionalU',D(40).sqrt()-6)
    put('RSch',D(48)**(O/6))
    eta=O/100
    ell=(((1+eta)/(1-eta)).ln()/3).sqrt()
    print('ANNULUS',ell.exp(),cost**(O/6)*(1-eta)**(O/3)*(-2*ell).exp())
def cases():
    C=D('2462.4').sqrt()
    E=D('1216.5')
    put('Wald_W',(8*pi)**2)
    put('CH.C',C)
    put('CH.D',E)
    put('delayCap',D(32)/3*(100-D(4).ln()))
    y=solve(O/10,lambda y:y*y*(C+E*y)-1,lambda y:y*(2*C+3*E*y))
    put('unitResponse',y)
    print('RESPONSE',y*y,(48/y**2)**(O/6))
    v=solve(D('.4'),lambda u:5*(u+u*u+u**3)-3,lambda u:5+10*u+15*u*u)
    f=1-v**4
    put('coexist.u',v)
    put('coexist.f',f)
    put('coexist.lambda',f*f/(1-v**3))
    for mass in (4,8,16,64,256,1024):
        M=D(mass)
        for tag,g in [('FL',Z),('BR',D('4.5'))]:
            name=tag+'.'+str(mass)+'.'
            # Solve in areal radius for M(r), differentiate, divide by T.
            den=lambda r:2*r*r-g
            massof=lambda r:(r**3+r)/den(r)
            deriv=lambda r:(3*r*r+1-4*r*massof(r))/den(r)
            r=solve(2*M,lambda r:massof(r)-M,deriv) if g else M+(M*M-1).sqrt()
            p=(2*r+3*g*M)/(r**3+r+g*M)
            temp=(1-p)/(4*pi*r)
            law=temp*2*pi*(r+M/deriv(r))-1
            for key,x in dict(x=r/(2*M),p=p,Tnorm=8*pi*M*temp,Sratio=(r*r+1+g*M/r)/(4*M*M),law=law).items():put(name+key,x)
            if not g:
                put(name+'innerS_over_pi',1+r**-2)
                put(name+'Sfirst_over_pi',r*r+(r*r).ln())
        loss=Z
        for _ in range(12):loss=(-4*M*M*(1-loss)**3).exp()
        r=2*M*(1-loss)
        name='P.'+str(mass)+'.'
        put(name+'x',1-loss)
        put(name+'Tnorm',(1-3*r*r*loss)/(1-loss))
        put(name+'logDeficit',(2*r*r).ln()-r**3/(2*M))
geometry()
cases()
# Scaled fixed equation. Series division U/T, then ordinary Cauchy products.
# Absolute curvature displacement. At fixed singularities determine the indicial
# multiplier numerically from the quadratic evaluated at 0,+1,-1.
getcontext().prec=100
A=D(18)/13
def coeffs(x):
    def shift(a,den):
        return [sum((D(a[j])*comb(j,i)*(x**(j-i) if j>i else O) for j in range(i,len(a))),Z)/den for i in range(len(a))]
    # expanded coefficients in increasing order
    return (shift([6,1],2),shift([6,-5],2),shift([36,-36,9],4),
            shift([2160,1665,255,-20],3456),shift([0,270,225,15,-10],1728),
            shift([48,1],384),shift([216,-102,-7],384),shift([0,108,-96,13],768))
def start(x,h,p):
    J,B,D2,f,g,l,m,k=(z[0] for z in coeffs(x))
    def N(y):
        return l*p+m*y+((f*p-g*y)/(3*h+J*p)-4*h+2*x*p)*(2*h+B*p+D2*y)
    b=(N(O)-N(-O))/2
    c=N(Z)
    a=N(O)-b-c
    if not x: q=-c/b
    else:
        roots=[2*c/(-b+sign*(b*b-4*a*c).sqrt()) for sign in (-1,1)]
        print('SHEETS',roots)
        q=min(roots)
        assert q<0<max(roots)
    assert abs(N(q))<D('1e-93')
    return (h,p,q),2*a*q+b
def series(x,data,n,ind=None):
    h,p,q=([v] for v in data)
    J,B,D2,f,g,l,m,k=coeffs(x)
    T,S,ratio,d=[],[],[],[]
    R=[x,O]
    for i in range(n+1):
        if i:
            h.append(p[i-1]/i)
            p.append(q[i-1]/i)
        T.append(3*h[i]+prod(J,p,i))
        S.append(2*h[i]+prod(B,p,i)+prod(D2,q,i))
        ratio.append((prod(f,p,i)-prod(g,q,i)-prod(T,ratio,i))/T[0])
        d.append(ratio[i]-4*h[i]+2*prod(R,p,i))
        rhs=prod(l,p,i)+prod(m,q,i)+prod(d,S,i)
        if ind is not None:
            if i==0:continue
            val=(rhs-sum(k[j]*(i+1-j)*q[i+1-j] for j in range(2,min(i,3)+1)))/(k[1]*i-ind)
            q.append(val)
            S[i]+=D2[0]*val
            ratio[i]-=g[0]*val/T[0]
            d[i]-=g[0]*val/T[0]
        elif i<n:
            val=(rhs-sum(k[j]*(i+1-j)*q[i+1-j] for j in range(1,min(i,3)+1)))/(k[0]*(i+1))
            q.append(val)
    return h,p,q
def at(charts,d):
    return tuple(poly(z,d) for z in charts)
def walk(center,initial,ind,dest,sign,order,scale,root=False):
    x=center
    y=initial
    result={}
    while dest:
        polys=series(x,y,order,ind if x==center else None)
        if x==center:ds=O/(512 if not x else 32)
        else:ds=min(D('.035'),min(abs(x-A),abs(x),abs(x-D('2.575')))/scale)
        if x<A and x>D('.4') and x<D('.8'):ds=min(ds,D('.016'))
        z=x+sign*ds
        while dest and sign*(dest[0]-z)<=0:
            pt=dest.pop(0)
            result[pt]=at(polys,pt-x)
        yy=at(polys,z-x)
        if root and (2*y[0]-x*y[1])*(2*yy[0]-z*yy[1])<=0:
            dx=Z
            for _ in range(10):
                H,P,Q=at(polys,dx)
                dx-=(2*H-(x+dx)*P)/(P-(x+dx)*Q)
            H,P,Q=at(polys,dx)
            assert abs(2*H-(x+dx)*P)<D('1e-92')
            result['root']=(x+dx,P,Q)
        x,y=z,yy
    return result
raw=Path('data/centers.json').read_text()
centers=re.findall(r'"(-?\d+\.\d{64})"',raw)
record=Path('data/shooting.txt').read_text()
pins=json.loads(Path('data/charts.json').read_text())
assert len(centers)>=12
for i in range(2):
    n='S'+str(i+1)+'.'
    H,h,p,P,c,pc=map(D,centers[6*i:6*i+6])
    printed=pins['origin_phi_slope_35dp'][i]
    assert 'phi0 '+printed[0]+' phi1 '+printed[1] in record
    assert [h,p]==list(map(D,pins['h_t_at_18_over_13_centers'][i]))
    assert D(2)**-185+D('1e-65')<D(2)**-184
    for v,ref in zip((H,P),printed):
        gap=D('5e-36')-abs(v/pi**2-D(ref))-(D(2)**-185+D('1e-65'))/pi**2
        print('ROUNDING SLACK',n,ref,gap)
        assert gap>0
    orig,i0=start(Z,H,P)
    germ,ia=start(A,h,p)
    print('INDICIAL',n,i0/coeffs(Z)[-1][1],ia/coeffs(A)[-1][1])
    g=-pi/(16*P)
    for k,v in dict(g=g,Sunit=-16*P,EH_R=-2*H/P,phi2=orig[-1]/pi**2,tadpole=2*H/pi**2,Wcancel=P/(4*pi**2)).items():put(n+k,v)
    put(n+'lambda',-H/(2*P))
    put(n+'q',germ[-1],'horizon')
    def grid(u):return D(u)/256
    points=[2]+list(range(16,321,16))
    right=[32,64,96,128,132,133,160,192,224,250]
    left=[-32,-35]
    zero=walk(Z,orig,i0,[grid(z) for z in points],1,74,9)
    minus=walk(A,germ,ia,[A+grid(z) for z in left]+[D('1.25'),O],-1,74,9)
    plus=walk(A,germ,ia,[A+grid(z) for z in right],1,74,9,True)
    for r in (O,D('1.25')):
        delta=max(abs(a-b) for a,b in zip(zero[r],minus[r]))
        print('SEAM max h,t,q gap',n,r,delta)
        assert delta<D('1e-48')
    for origin,steps,vals,unit in [(Z,points,zero,'verify'),(A,left,minus,'horizon'),(A,right,plus,'horizon')]:
        for idx in steps:
            r=origin+grid(idx)
            v,t,q=vals[r]
            for k,val in dict(h=v,t=t,trace=2*v-r*t).items():put(n+str(idx)+'.'+k,val,unit)
    r,t,q=plus['root']
    alt=walk(A,germ,ia,[A+grid(144)],1,84,12,True)['root']
    diff=max(abs(a-b) for a,b in zip(alt,(r,t,q)))
    print('REFINEMENT root,t,q max gap',n,diff)
    assert diff<D('1e-55')
    mass=(t-r*q)/(3*q)
    slope=128*pi**2*(1-r/12)/2
    print('ROOT',n,r,t,q,mass,-16*t,slope)
    for k,val in dict(rho=r,t=t,qroot=q,m2=mass,S_unit=-16*t,dS_dw_unit=slope,S_dS=-16*t*12/r,
                      S_Nariai=-16*t*4/r,w_zero_unit=16*t/slope,w_critical=-3*t/(r*pi*pi)).items():put(n+k,val,'horizon')
    for j in (0,1):
        vals=[]
        for sign in (-1,1):
            v=[h,p]
            v[j]+=sign*D('1e-12')
            test,ind=start(A,*v)
            vals.append(walk(A,test,ind,[A+grid(144)],1,49,7,True)['root'][0])
        print('LOCAL PARTIAL rho wrt',('h','t')[j],n,(vals[1]-vals[0])/D('2e-12'))
assert len(rows)==358
print('PASS independent points',len(rows))
