"""Compute plotting coordinates in the physical variables. Emit TeX macros on stdout."""
from flint import fmpq as Q, arb, ctx
ctx.prec=220
ctx.threads=1
def coords(name,rows):
    def fmt(x):
        a=arb(x)
        if not a.is_finite() or a.rad()>arb("1e-14"): raise ArithmeticError(x)
        return '%.9f'%float(a)
    print(r"\def\points"+name+"{"+" ".join('('+fmt(x)+','+fmt(y)+')' for x,y in rows)+"}")
for k,fun in [('A',lambda t:(3*t-1)**2),('B',lambda t:4*t*t)]:
    coords('Smooth'+k,[(Q(i,150),fun(Q(i,150))) for i in range(151)])
    coords('Zoom'+k,[(Q(i,300),fun(Q(i,300))) for i in range(121)])
def value(t):
    x=arb(t)
    c=x.cos()
    f=c*c.atanh()-1
    w=24*(1+5*c*c)/x.sin()**4
    return f,w
for k,sign in [('Plus',1),('Minus',-1),('Einstein',0)]:
    ts=[Q(i,400) for i in range(88,361)]
    coords(k,[(x,f+sign*w/50000) for x in ts for f,w in [value(x)]])
ts=[Q(i,400) for i in range(1,235)]
coords('Critical',[(x,10000*f/w) for x in ts for f,w in [value(x)]])
H=D=Q(0)
a=[];b=[]
for n in range(1,1025):
    D+=Q(1,n**4)-4*H/n**3
    if n & (n-1)==0:
        t=Q(1,n*(n+1))
        x=D+2*t
        y=Q(1,n*n)+Q(1,(n+1)**2)+2*(2*H+Q(1,n))*t
        a.append((n.bit_length()-1,arb(x).log()/arb(10).log()))
        b.append((n.bit_length()-1,arb(y).log()/arb(10).log()))
    H+=Q(1,n)
coords('Upper',a)
coords('Lower',b)
