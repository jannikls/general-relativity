"""High precision spot comparison via direct differentiation of physical x functions."""
import subprocess, random
import mpmath as mp
mp.mp.dps=75
rng=random.Random(815)
cases=[]
for reg,widths in enumerate([(8,1,1),(.125,8,1),(.125,1,4),(.25,1,1)]):
    while sum(c[0]==reg for c in cases)<32:
        i,j,k=[rng.randrange(1,int(65536*w)) for w in widths]
        if reg!=3 or i*k<=65536**2//8: cases.append((reg,i,j,k))
p=subprocess.run(['./coeff'],input=''.join('%d %d %d %d\n'%t for t in cases),text=True,capture_output=True,check=True)
rows=p.stdout.splitlines()
if len(rows) != len(cases):
    raise ValueError('coefficient row count mismatch')
mx=[0]*10
for (reg,i,j,k),row in zip(cases,rows):
    z,D,h=[mp.mpf(t)/65536 for t in [i,j,k]]
    if reg==0:x=z
    if reg==1:x=1/z;D=D*z
    if reg==2:x=1/(z*D);h=h*z
    if reg==3:x=1/(z*h*D)
    q=1-D;kap=D*h;e=8/(3+mp.sqrt(9+16*q));amp=q*(1-h)/2
    r=mp.findroot(lambda t:kap*t**3+(1+D+kap)*t**2-4,mp.mpf('1.5'))
    X=D*x;Y=kap*x
    def R(t):return kap*t*t+2*(1+D)*t+4
    def U(t):return t/(t+2)
    def T(t):return 2+D*t
    def rho(t):return t*(2*kap*t+2*(1+D))/R(t)
    def dot(f,t):return t*mp.diff(f,t)
    def n(t):return U(t)/2+rho(t)/4
    def p(t):return (2*D**2*t**3+7*D*t*t+(3-D)**2*t-4*D)/(t+2)/T(t)**2
    def v(t):return dot(n,t)+n(t)**2-rho(t)*n(t)/2+U(t)*(2-q*e/T(t)+p(t))
    def b(t):return U(t)*(e-2/T(t))
    def Z(t):return (t-r)/(t+r)
    def G(t):return amp/(2+D*(t-r)*Z(t))
    def f(t):return Z(t)*(1+Z(t)/5)*(1+amp/2-G(t))
    def H(t):return f(t)*dot(G,t)
    def g(t):return dot(f,t)+H(t)
    def P(t):return 12*r*t/(t+2*r)/(t+8*r)
    def lag(w):
        def J(t):return dot(w,t)-rho(t)*w(t)/2
        return (rho(x)*J(x)-dot(J,x))/2
    def drift(w):return f(x)*(rho(x)*w(x)-dot(w,x))+H(x)*w(x)
    scale=x if reg==0 else 1
    fac=[D,X,1,1][reg]
    mg=-H(x)*R(x)*D/(4*q*(1-h)*scale*fac**2*Z(x)**2)
    if reg>=2:mg*=(2*(1+D)+(Y if reg==2 else 4))/(R(x)/x)
    hx=0 if reg==0 else -H(x)*X/(q*Z(x)**2*fac)
    expected=[(drift(v)+lag(g))/scale,drift(b)/scale,drift(U)/scale,mg,hx,g(x)/scale,dot(g,x)/scale,lag(P)/scale,P(x)/scale,H(x)/scale]
    values=list(map(mp.mpf,row.split()))
    if len(values)!=len(expected) or not all(map(mp.isfinite,values)):
        raise ValueError(("malformed coefficient row",reg,row))
    for j,(value,ref) in enumerate(zip(values,expected)):
        error=abs(value-ref)/(1+abs(ref))
        if not (error<mp.mpf("1e-49")):
            raise ValueError((reg,x,j,error,value,ref))
        mx[j]=max(mx[j],float(error))
print("128 physical points, 10 coefficients per point, max error divided by (1+abs(ref))",max(mx))
print("PASS",mx)
