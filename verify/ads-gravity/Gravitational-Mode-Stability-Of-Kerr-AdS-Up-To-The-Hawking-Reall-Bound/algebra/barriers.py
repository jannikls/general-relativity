if not __debug__: raise SystemExit("Unoptimized Python required")
"""Generate power tensors, check all exact changes of variables and the energy estimates."""
import sympy as S
from sympy import diff, cancel, factor, Rational as Q
from pathlib import Path
from math import comb
def check(e):
    if cancel(S.together(e))!=0: raise ValueError(factor(e))
u,a,p,t,m,x,q,y,z,r=S.symbols('u a p t m x q y z r',real=True)
b=1+a*a
B=(1-u*u)*(1-a*a*u*u)
G=p+a*t*u*u+B.diff(u)
H=(3*a+(2*(1-a)+t)/(1+u))/(1+a*u)
def angular(h):
    j=h-G/B
    reduced=6*a-6*a*a*u*u-6*a*t*u-t*t+(B.diff(u)+2*(p+a*t*u*u))*h-B*(h*h+h.diff(u))
    check(S.together(G**2/B-8*a*t*u-18*a*a*u*u-t*t+2*b+6*a-diff(B*j,u)-B*j*j-reduced))
    return cancel(reduced)
def stationary():
    h=H
    c=(1+a)*(1-a*u)/(1+a*u)
    check(angular(h)-2*a*(1-a)*(1-u)/(1+a*u)-c*(t-2*(1-a))-2*(p-t)*h)
    check(angular(3*a/(1+a*u)).subs({p:0,t:0})-6*a*(1-a)*(1-u)/(1+a*u))
    check((B*h-G).subs({p:2*(1-a*a)-a*t,u:1}))
    check((1+a)*m*(1-a)-(1+a)*t-(m*(1-a*a)-a*t-t))
    check((2*(1+a)*h-c)*(1+a*u)/(1+a)-(1+3*a+(1+u)*a+2*((1-a)*(1-u)+t)/(1+u)))
    g=angular(h-(1-a)/(2*(1-u))).subs(p,1-a*a-a*t)
    check(diff(g,t,2)+4*(1+a)/((1+u)*(1+a*u)))
    for i,w in enumerate([0,1-a]):
        den=4*(1-u)*((1+u)*(1+a*u) if i==0 else 1)
        poly=cancel(g.subs(t,w)*den/(1-a))
        emit('dipole'+str(i),poly.subs(u,2*z-1),[a,z])
    F=q+b*x*x-(q+b+y)*x**3+y*x**4
    P=(1-x)**2*(1+2*x)
    j=diff(P,x)/P-diff(F,x)/F
    rem=diff(F,x)**2/F-Q(3,2)*diff(F,x,2)+3*b-diff(F*j,x)-F*j*j
    check(rem-2*b-6*a-(6*(q-a)+3*x*(b+q+y-4*a))/(1+2*x))
    check((b+q+y-4*a).subs(y,a*a/q)-(1-a)**2-(q-a)**2/q)
    check(F-q*(1-x*x)**2-x*x*(1-x)*(b+2*q+(q-y)*x))
    check((x**4*((r*r+a*a)*(1+r*r)-(q+a*a)*(1+q)*r/S.sqrt(q))/q).subs(r,S.sqrt(q)/x)-F.subs(y,a*a/q))
    check((1+a)*m*(1-a)-m*a*(1-a*a)*(1+a)/(q+a*a)-(1+a)*m*(1-a)*(q-a)/(q+a*a))
    print('Stationary angular completions, dipole concavity, radial ground state OK')
def rates():
    A=1+y*x*x
    f=A*(x*x+q)-(1+y)*(1+q)*x**3
    W=f/A**2
    C=-2*x*(1-y*q)/A+(1+y)*(1+q)*x*x*(3-y*x*x)/A**2
    J=C+4*W/x
    H0=1-y*W
    V=18*(q/x**2+q*y*z)*W-J**2-J*W/x-(y-2/x**2)*W**2
    tests={'lapse':(53*H0-50*(1-y*q))*A**2,'drift':(16*H0-C*C)*A**4,
           'shear':(1-5*y*x*x*W)*A**2,'source':(1-8*y*x*x*W**2)*A**4,
           'Vpos':(18+V)*A**4,'Vneg':(18-V)*A**4}
    for name,e in tests.items():
        P=cancel(e)
        for i,v in enumerate([P,cancel(P.subs(q,q/y)*y**S.degree(P,q)).subs(y,1+2*y)]):
            for end in ([0,1] if v.has(z) else [0]):
                emit(name+str(i)+str(end),v.subs(z,end),[x,q,y])
    emit('polar',2+diff(B,u).subs(u,2*z-1),[a,z])
    # b0=11, X=sqrt(H)|R Y F|, U=R|F_xi|, K=R|kF|
    h=Q(53,50)
    # upper bounds 2|C|sqrt(Xi)/H, |source|*sqrt(Xi/H), shear, shear remainder
    for upper,squared in [(Q(33,4),64*h),(Q(15,4),64*h/5),(1,Q(4,5)),(Q(3,2),16*h/8),(6,64*4*Q(1,8))]:
        if upper**2<squared: raise ValueError('Young bound')
    mat=S.Matrix([[11-Q(33,4)-24*h/11,-Q(3,44),-Q(15,8)],[-Q(3,44),11,-Q(1,2)],[-Q(15,8),-Q(1,2),11]])
    minors=[mat[:i,:i].det() for i in [1,2,3]]
    if min(minors)<=0:raise ValueError(minors)
    print('rate matrix leading minors',minors)
def emit(name,p,syms):
    P=S.Poly(p,*syms,domain=S.ZZ)
    deg=list(P.degree_list())
    lines.append(' '.join(map(str,[name,len(syms),*deg,len(P.terms())])))
    lines.extend(' '.join(map(str,[*idx,n])) for idx,n in P.terms())
    # independent exact Bernstein transform with common binomial scales
    net=dict(P.terms())
    from itertools import product
    for axis,n in enumerate(deg):
        def entry(I):
            return sum(net.get(I[:axis]+(k,)+I[axis+1:],0)*Q(comb(I[axis],k),comb(n,k)) for k in range(I[axis]+1))
        net={I:entry(I) for I in product(*(range(d+1) for d in deg))}
    def prove(v,depth):
        if min(v.values())>=0: return 1
        if depth>=36: raise ValueError(name)
        axis=depth%len(deg)
        n=deg[axis]
        left,right={},{}
        for I in v:
            if I[axis]:continue
            def idx(j):return I[:axis]+(j,)+I[axis+1:]
            row=[v[idx(j)] for j in range(n+1)]
            for j in range(n+1):
                left[idx(j)],right[idx(n-j)]=row[0],row[-1]
                row=[(l+r)*Q(1,2) for l,r in zip(row,row[1:])]
        return prove(left,depth+1)+prove(right,depth+1)
    print(name,deg,'nonnegative Bernstein leaves',prove(net,0))
lines=[]
