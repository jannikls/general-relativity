"""Differentiate at fixed o,Z,U,E in y; only then translate into the nonnegative cone."""
import json, functools, hashlib, sys
from pathlib import Path
import sympy as sp

if not __debug__:
    raise RuntimeError("Assertions required")
print("Python",sys.version.split()[0],"SymPy",sp.__version__,flush=True)
y,o,z,u,e = sp.symbols("y o Z U E")
s = o-y
P = y*(y-1)*(z-y)
H = 2*P+s*sp.diff(P,y)
V = u/y-u/(2*o)+2*z+3*s+e
D = 2*y*o
Vn = sp.cancel(D*V)
Nb = 5*H*s*Vn
Db = 6*H*D+5*s**2*Vn
b = Nb/Db
# Check the actual b and clear (6) by elementary identities prior to expansion.
assert sp.cancel(b*(6*H+5*s*s*V)-5*H*s*V)==0
Vprime = sp.cancel(sp.diff(V,y)*D**2)
bprime = sp.diff(Nb,y)*Db-Nb*sp.diff(Db,y)
# Work in the independent variables, then evaluate the expression DAG over ZZ[X,S,C,U,E].
Q = o*(2*s*Vn*Nb*D*Db-Nb**2*D**2+2*P*s*Vprime*Db**2-P*bprime*D**2)
X,S,C = sp.symbols("X S C")
variables=(X,S,C,u,e)
def poly(a):
    return sp.Poly(a,*variables,domain=sp.ZZ)
sub={y:poly(1+X), o:poly(1+X+S), z:poly(1+X+S+C), u:poly(u), e:poly(e)}

@functools.cache
def expand(f):
    if f in sub: return sub[f]
    if f.is_Integer: return poly(f)
    if f.is_Add: return sum(map(expand,f.args),poly(0))
    if f.is_Mul: return functools.reduce(lambda p,q:p*q,map(expand,f.args),poly(1))
    if f.is_Pow and f.exp.is_Integer and f.exp>=0: return expand(f.base)**int(f.exp)
    raise ValueError(f)

result={k:int(v) for k,v in expand(Q).terms()}
print("degree",expand(Q).degree_list(),"terms",len(result),"min",min(result.values()),"max",max(result.values()),"sum",sum(result.values()),flush=True)
assert len(result)==2628 and min(result.values())==100
def canonical(data):
    return "".join(",".join(map(str,(*key,value)))+"\n" for key,value in sorted(data.items())).encode()
print("X,S,C,U,E,value lexicographic CSV sha256",hashlib.sha256(canonical(result)).hexdigest())
assert hashlib.sha256(canonical(result)).hexdigest()=="306254f646847af6f561487b24cbe9791e1958e596e95db2d23e5bc77b2a83db"
assert max(result.values())==1668284800 and sum(result.values())==92319810048
assert canonical(result)==Path(__file__).with_name("multiplier.csv").read_bytes()
if "--lean-tables" in sys.argv:
    lean=Path(__file__).resolve().parents[2]/"lean/KdsAll/Coefficients.lean"
    source=lean.read_text()
    print("Coefficients.lean sha256",hashlib.sha256(source.encode()).hexdigest())
    table,_=json.JSONDecoder().raw_decode(source.split("def coeffs :",1)[1].split(":=",1)[1].lstrip())
    verified={}
    def walk(row,powers=()):
        if len(powers)==5:
            assert type(row)==int and row>=0
            if row: verified[powers[::-1]]=row
        else:
            assert type(row)==list
            for i,col in enumerate(row): walk(col,powers+(i,))
    walk(table)
    assert result==verified
print("PASS all nonzero positions and coefficients, zero otherwise")
