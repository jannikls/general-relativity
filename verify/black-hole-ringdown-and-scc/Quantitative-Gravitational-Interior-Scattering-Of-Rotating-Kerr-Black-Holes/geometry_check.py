"""Cross-check the horizontal-frame Ricci expressions against the shared
connection implementation on an independent, curved metric jet."""
if not __debug__: raise SystemExit("Unoptimized Python required")
import sympy as s
import derive as d
from grproof import verify_kit
u,v,t,f=s.symbols('u v t phi')
coords=(u,v,t,f)
origin={x:0 for x in coords}
h=1+u+2*v-t+u*v+2*v*t+t*t
k=1+u+v+t
fields=[1+h*h,h,s.S.One,1+u+2*v+3*t+u*t+v*v,
        v*k+u+t*t,t+u*u+u*v-v*t]
metric=d.G.xreplace(dict(zip(d.z['x'],fields)))
subs={}
for name,syms in d.z.items():
    for q,r in zip(syms,fields):
        expr=r if name=='x' else s.diff(r,*(dict(zip('uvt',coords))[c] for c in name))
        subs[q]=expr.subs(origin)
conn=verify_kit.christoffel(metric,coords)
def value(y):return y.subs(origin)
def curvature(j,k):
    total=0
    for i in range(4):
        total+=value(conn[i,j,k].diff(coords[i])-conn[i,j,i].diff(coords[k]))
        for l in range(4):
            total+=value(conn[i,i,l])*value(conn[l,k,j])-value(conn[i,k,l])*value(conn[l,i,j])
    return s.simplify(total)
vals=[]
for i in range(4):
    for j in range(i,4):
        w=curvature(i,j)
        if w!=s.simplify(d.Ric(i,j).xreplace(subs)):raise ArithmeticError((i,j,w))
        vals.append(w)
print('PASS independent 4D connection, ten Ricci entries',*vals)
