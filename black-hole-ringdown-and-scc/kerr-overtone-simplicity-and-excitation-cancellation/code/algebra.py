"""Independent exact reduction checks in SymPy."""
if not __debug__: raise RuntimeError("Run without -O")
def run():
    from sympy import symbols, I, diff, cancel, expand, rem, sqrt, factorial
    z,h,w,A,a=symbols('z h w A a')
    r=1-h+2*h*z
    delta=4*h*h*z*(z-1)
    K=(r*r+a*a)*w-2*a
    lam=A+a*a*w*w-4*a*w
    V=(K*K+4*I*(r-1)*K)/delta-8*I*w*r-lam
    d=3-2*I*w-2*I*(w-a)/h
    p=I*w*h
    Y=4-A-(w*a)**2+2*d*p-4*I*p*w-4*p+4*w*w+10*I*w
    x,y,Z,U=d+1,d,4*p+4*I*w+6,Y+d*(1+4*I*w)-20*I*w
    b,v,R,t=Z-2*x,U-2*y,4*p-Z+x,Y-U+y
    # logarithmic derivative of the prefactor in z
    L=2*I*h*w+(3+2*I*w)/z+(1+d)/(2*z*(z-1))
    first=2*L*z*(z-1)-(2*z-1)
    second=(diff(L,z)+L*L)*z*(z-1)-(2*z-1)*L+V
    assert cancel(first-(4*p*z*z+(d-R-1-4*p)*z+R+1))==0
    num,den=cancel(second-v-(1+R+t)*(1-1/z)).as_numer_denom()
    assert rem(num,a*a+h*h-1,a)==0 and not den.has(a)
    # x=1-1/z. Coefficients of y'', y', y.
    X=symbols('X')
    assert cancel((z*(z-1)/z**4).subs(z,1/(1-X))-X*(1-X)**2)==0
    assert cancel(((first-2*(z-1))/z**2).subs(z,1/(1-X))-d-(b-2)*X-(R+3)*X**2)==0
    # Radial incoming and outgoing waves in the weighted Wronskian
    u=symbols('u')
    assert expand((u**3*(3/u+I*w)-u**3*(-1/u-I*w))/u**3-4/u)==2*I*w
    # W=C dw^2 + D da + E dw da + J dw^3. N=N0+N1 dw.
    C,D,E,J,N0,N1,k,s,T=symbols('C D E J N0 N1 k s T',nonzero=True)
    b=-(E+J*k**2)/(2*C)
    out=[]
    for sig in (1,-1):
        x=sig*k*s+b*s**2
        W=expand(C*x*x-C*k*k*s*s+E*x*s*s+J*x**3)
        assert not W.coeff(s,2) and not W.coeff(s,3)
        den=expand(2*C*x+E*s*s+3*J*x*x)
        f=cancel((N0+N1*x)/(den/s))
        assert cancel(f.subs(s,0)-sig*N0/(2*C*k))==0
        out.append((f.subs(s,0),diff(f,s).subs(s,0),sig*k))
    assert cancel(sum(t[0] for t in out))==0
    assert cancel(sum(g-I*T*k0*f for f,g,k0 in out)-N1/C+J*N0/C**2+I*T*N0/C)==0
    print('SymPy radial equation, wave normalization and Puiseux identities passed')
if __name__=='__main__':run()
