"""Polynomial Euler derivatives in harmonic gauge, then GR order reduction."""
from guard import archive, files
files('walls.json')
from flint import fmpq as Q,fmpq_mpoly_ctx
import json
ring=fmpq_mpoly_ctx.get(('x1','x2','x3','v1','v2','v3'))
gens=ring.gens()
x,v=gens[:3],gens[3:]
I=range(3)
S=sum(v)
r=[(x[i]**2-(x[j]-x[l])**2)/2 for i,j,l in [(0,1,2),(1,2,0),(2,0,1)]]
w=[-a for a in r]
def d(f):
    return sum(2*v[i]*x[i]*f.derivative(i)+w[i]*f.derivative(3+i) for i in I)-k*S*f
def drop(rows,index=None):
    out=0
    for tup,c in rows:
        exponent=list(tup)
        if index is not None:
            c*=exponent[index]
            exponent[index]-=1
        if not c: continue
        val=ring.constant(c)
        for t,n in zip(gens+tuple(w),exponent):
            if n: val*=t**n
        out+=val
    return out
data=json.load(open('walls.json'))
result={}
for name,k in [('J',4),('X2',6),('Y2',6)]:
    rows=[(list(map(int,a.split(',')))+t[:6],Q(t[6])) for a,terms in data[name].items() for t in terms]
    F=drop(rows)
    fx,fv,fw=([drop(rows,j+i) for i in I] for j in (0,3,6))
    mom=[fv[i]-d(fw[i]) for i in I]
    H=sum(v[i]*mom[i]+w[i]*fw[i] for i in I)-F
    L=[2*x[i]*fx[i]-k*F-d(mom[i]) for i in I]
    if not (d(H)+sum(v[i]*L[i] for i in I)==0): raise AssertionError('forces.py check 35')
    src=[(t-sum(L)/2)/2 for t in L]
    result[name]={}
    for key,P in zip(('energy','s1','s2','s3'),[H]+src):
        W={}
        for exp,c in P.to_dict().items():
            if not (sum(exp)==k+2 and sum(exp[:3])%2==0): raise AssertionError('forces.py check 41')
            W.setdefault(','.join(map(str,exp[:3])),[]).append([*map(int,exp[3:]),str(c)])
        result[name][key]=W
        one={key:rows for key,rows in W.items() if key.endswith(',0,0') and int(key[0])>=6}
        print(name,key,len(P.to_dict()),'terms',len(W),'walls',one)
    print(name,'Noether PASS')
with open('forces.json','x') as out:
    json.dump(result,out,sort_keys=True)
    out.write('\n')
files('forces.json')
print('PASS')

