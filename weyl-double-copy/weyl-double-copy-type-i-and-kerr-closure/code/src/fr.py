# exact rational-function arithmetic over Q (python-flint multivariate polynomials) + Singular driver
import flint, subprocess, time, sys
import os; SING=os.environ['SINGULAR']
class Ctx:
    def __init__(s,names):
        s.names=names; s.c=flint.fmpz_mpoly_ctx.get(names,'degrevlex'); s.one=s.c.constant(1)
        s.g=[FR(s,x,s.one) for x in s.c.gens()]
    def k(s,a,b=1): return FR(s,s.c.constant(a),s.c.constant(b))
class FR:
    __slots__=('C','n','d')
    def __init__(s,C,n,d,red=True):
        s.C=C
        if red:
            if n==0: d=C.one
            else:
                g=n.gcd(d)
                if g!=C.one: n=divmod(n,g)[0]; d=divmod(d,g)[0]
        s.n,s.d=n,d
    def _c(s,o): return o if isinstance(o,FR) else s.C.k(o)
    def __add__(s,o): o=s._c(o); return FR(s.C,s.n*o.d+o.n*s.d,s.d*o.d)
    __radd__=__add__
    def __neg__(s): return FR(s.C,-s.n,s.d,False)
    def __sub__(s,o): return s+(-s._c(o))
    def __rsub__(s,o): return s._c(o)-s
    def __mul__(s,o): o=s._c(o); return FR(s.C,s.n*o.n,s.d*o.d)
    __rmul__=__mul__
    def __truediv__(s,o): o=s._c(o); assert o.n!=0; return FR(s.C,s.n*o.d,s.d*o.n)
    def __rtruediv__(s,o): return s._c(o)/s
    def __pow__(s,k): return FR(s.C,s.n**k,s.d**k,False) if k>=0 else FR(s.C,s.d**-k,s.n**-k,False)
    def diff(s,i): return FR(s.C,s.n.derivative(i)*s.d-s.n*s.d.derivative(i),s.d*s.d)
    def zero(s): return s.n==0
def der(M,e):   # M: list of FR (derivative of each generator)
    r=e.C.k(0)
    for i,m in enumerate(M):
        if m is not None:
            t=e.diff(i)
            if not t.zero(): r=r+t*m
    return r
def strip(e,bad):
    """product of the distinct irreducible factors of the numerator, bad factors removed"""
    if e.n==0: return e.n
    c,fl=e.n.factor(); out=e.C.one; B=[b.n if isinstance(b,FR) else b for b in bad]
    for f,_ in fl:
        if any(f==b or f==-b for b in B): continue
        out=out*f
    return out
def facs(p): return [(f,m) for f,m in p.factor()[1]]
def st(p): return str(p).replace('**','^')
def sing(name,vs,eqs,bad,ch='0',T=20,elim=''):
    src='ring R=%s,(w,%s),dp;\noption(redSB);\nideal I=%s,1-w*%s;\nideal G=slimgb(I);\n"GB",size(G),"dim",dim(G);if(size(G)<9){G;}\nquit;\n'%(ch,','.join(vs),',\n'.join(st(e) for e in eqs),'*'.join('(%s)'%st(b.n if isinstance(b,FR) else b) for b in bad))
    open(name+'.sing','w').write(src); t=time.time()
    try: o=subprocess.run([SING,'-q',name+'.sing'],capture_output=True,text=True,timeout=T).stdout[:900]
    except subprocess.TimeoutExpired: o='TIMEOUT'
    print('  [%s char %s] %s (%.1fs)'%(name,ch,o.strip().replace('\n',' ; '),time.time()-t),flush=True)
    return o
