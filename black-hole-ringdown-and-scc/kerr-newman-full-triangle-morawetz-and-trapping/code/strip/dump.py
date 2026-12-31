if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import pickle, sympy as sp, sys, time
nm=sys.argv[1]; t=time.time()
x,X0,q2,K,c0,c1,u0=sp.symbols("x x0 q2 K c0 c1 u0")
P,d=pickle.load(open("%s.pkl"%nm,"rb"))
s=1; val={x:1,X0:sp.Rational(3,2),q2:sp.Rational(1,2),K:sp.Rational(1,4),c0:10,c1:3,u0:2}
fl=sp.factor_list(d)
for b,e in fl[1]:
    if b.subs(val)<0 and e%2: s=-s
if fl[0]<0: s=-s
G=sp.Poly(P.as_expr(),x,X0,q2,K,c0,c1,u0)
out=[]
for mon,co in G.terms(): out.append((mon,int(sp.Rational(co).p)*s,int(sp.Rational(co).q)))
pickle.dump(out,open("%s.mon"%nm,"wb")); print(nm,"sign",s,"terms",len(out),"deg",G.degree(x),"factors",fl[1],"%.1fs"%(time.time()-t))

