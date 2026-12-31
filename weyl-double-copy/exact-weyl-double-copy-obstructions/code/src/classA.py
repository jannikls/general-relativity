"""Differential elimination in characteristic zero. All resultants are over Q.
D is proper complex time, T = D + (weight/2) sum N. Axis 1 selected.
"""
from sympy import symbols, expand, cancel, factor, fraction, diff, resultant, degree, Poly, solve
p,v,w,z,A,t=symbols('p v w z A t')
k=[p,v,w]
N=symbols('N1:4')
H=[k[i]-N[i]+sum(N)/2 for i in range(3)]
l=[k[i]*N[i]+k[i-1]*k[i-2] for i in range(3)]
def D(f):
    return expand(sum(diff(f,k[i])*(l[i]-k[i]*H[i])+diff(f,N[i])*N[i]*(2*H[i]-sum(H)) for i in range(3)))
def prove(x):
    assert cancel(x)==0, factor(x)
aa,bb=l[1]-l[0],l[2]-l[0]
a=-(1-z)*p-2*w-z*v
b=-(z-1)*p-2*z*v-w
prove(D(sum(l)))
for term,c in [(aa,a),(bb,b)]:prove(D(term)-aa*c.subs(z,bb/aa))
for i in range(3):
    prove(H[i-1]+H[i-2]-N[i]-k[i-1]-k[i-2])
    prove(D(k[i])+k[i]*sum(N)/2-2*l[i]+k[i]**2+k[i-1]*k[i-2])
L=[-A*(1+z)/3,A*(2-z)/3,A*(2*z-1)/3]
d=[2*L[i]-k[i]**2-k[i-1]*k[i-2] for i in range(3)]
Z=expand(b-z*a)
V=dict(zip([p,v,w,z],d+[Z]))
T=lambda f: expand(sum(diff(f,x)*y for x,y in V.items()))
G=w-p-z*z*(v-p)
prove(G+Z-2*z*(w-v))
J=T(G)
F=expand(2*z*(1-z)*(p*G+J)+(3*z-1)*Z*G)
num=lambda f:fraction(cancel(f))[0]
print('trace, two eigenvalue differences, three weights, Maxwell coefficients OK')
print('G=',G,' Z=',Z)
# Nonzero N1. G=0; s=v-p. Include s=0 in this check.
s=symbols('s')
M={v:p+s,w:p+z**2*s}
prove(J.subs(M)+2*z*(z-1)*(A+3*z*(z+1)*s*s))
prove(Z.subs(M)-2*z*(z-1)*(z+1)*s)
# Normalize by s. In the new clock d/dtau = D/s.
U=-3*z*(z+1)
M={v:p+1,w:p+z**2,A:U}
S=T(v-p)
nsum=sum((L[i]-k[i-1]*k[i-2])/k[i] for i in range(3))
sub=lambda f:cancel(f.subs(M))
P=sub(d[0]-p*S)
W=sub(Z)
E=num(diff(U,z)*W-U*sub(a+nsum-2*S))
E1=num(diff(E,p)*P+diff(E,z)*W)
R=factor(resultant(E,E1,p))
assert R!=0 and R.free_symbols=={z}
print('N1 nonzero: compatibility numerator',factor(E))
print('resultant',R)
# N1=0: v=1, t=w/v, p now k1/k2. z=-1 impossible since v*w≠0
M0={v:1,w:t,A:-3*t/(1+z)}
sub0=lambda f:cancel(f.subs(M0))
P0,T0,W0=[sub0(x) for x in (d[0]-p*d[1],d[2]-t*d[1],Z)]
def jet(f):return num(diff(f,p)*P0+diff(f,t)*T0+diff(f,z)*W0)
# x = k*ratio, with D log k = Z/(2z). Differentiate x directly in
# the unnormalized clock and impose N1=0. No division by G.
ratio=-G/(2*z*(1-z))
prove(F+4*z**2*(1-z)**2*(T(ratio)+(p+Z/(2*z))*ratio))
f=num(sub0(F)); f1=jet(f); f2=jet(f1)
r1,r2=[resultant(f,u,p) for u in (f1,f2)]
print('N1 zero: normalized closure numerator',factor(f))
print('projection degrees',[(degree(r,t),degree(r,z)) for r in (r1,r2)])
# Prove Res_t is nonzero by exact evaluation preserving both t-degrees
for r in [r1,r2]: assert degree(r,t)==degree(r.subs(z,3),t)
witness=resultant(r1.subs(z,3),r2.subs(z,3),t)
assert witness
print('Res_t at z=3:',factor(witness))
# Constant z: eliminate p, then t directly, without dividing by any linear coefficient in t
zp=solve(W0,p)[0]
c0=num(f.subs(p,zp)); c1=num(jet(W0).subs(p,zp))
rc=factor(resultant(c0,c1,t))
print('constant z: p=',zp,'; constraints',factor(c0),factor(c1),'resultant',rc)
assert all(d.as_expr() in [z,z+1,z-1] for d,_ in Poly(rc,z).factor_list()[1])
assert rc!=0
print('PASS for all N patterns and choices of axis by cyclic relabeling')

# Optional exact integer coefficient streams for a separate Arb determinant check.
if __name__=='__main__' and '--coefficients' in __import__('sys').argv:
    def emit(tag,f,x):
        items=Poly(f.subs(z,3),x).all_coeffs()
        assert all(y.is_Integer for y in items)
        print('const char* '+tag+'[] = {'+', '.join('"'+str(y)+'"' for y in items)+'};')
    emit('case1a',E,p);emit('case1b',E1,p)
    emit('case0a',r1,t);emit('case0b',r2,t)
