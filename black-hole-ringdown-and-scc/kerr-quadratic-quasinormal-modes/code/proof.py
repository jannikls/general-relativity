"""Arb DCT-I, tube membership, independent holdouts and shape tests."""
from angular import *
from pathlib import Path
from bernstein import analyze,unit
import json,platform,csv
def decode(pair):return (R(pair[0])/10**34).union(R(pair[1])/10**34)
def main():
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=540;ctx.threads=1
    def load(name):return {p.stem:json.loads(p.read_bytes()) for p in Path('records',name).glob('*.jsonl')}
    grid={**load('points'),**load('extra')}
    nodes={int(k):v for k,v in {**load('curve'),**load('refine'),**load('phase')}.items()}
    nodes[0]=grid['0.999'];nodes[33]=grid['0']
    check(len(nodes)==34 and len(grid)==29,'inventory',len(nodes),len(grid))
    for j,d in nodes.items():
        a=((1+(R(j)/33).cos_pi())*R(1999).log()/4).tanh()
        check((R(d['spin'])-a).abs_upper()<R('1e-80'),'abscissa',j)
        if j not in (0,33):check(R(d['spin']).contains(a),'abscissa inclusion')
    path=list(csv.reader(open('line/path0.csv')))
    links=[]
    for d in list(nodes.values())+[v for a,v in grid.items() if a not in ['0','0.999']]:
        z=R(d['spin'])
        idx=next(j for j,r in enumerate(path) if int(r[0])<=round(float(z)*10**10)<=int(r[1]))
        r=path[idx];l,u=map(int,r[:2])
        check((l==0 or z>R(l)/10**10) and (u==9990000000 or z<R(u)/10**10),'panel')
        ctx.prec=128
        a=(R(l+u)/(2*10**10)).mid()
        w,E,p,q,g=[C(*r[i:i+2]).mid() for i in range(5,15,2)]
        r,t=[R(s).mid() for s in r[15:17]]
        exact=C(*map(decode,d['w'][:2]))
        ev=eig(2,z*exact,34,1)[0][0]
        dw=exact-w-p*(z-a)
        check(abs(dw)<r and abs(ev-E-q*(z-a)-g*dw)<t,'tube membership',z)
        links.append(idx)
        ctx.prec=540
    coeff={}
    for basis in ['Y','S','S5','S6']:
        for c in ['dir','mix','total']:
            key=basis+'_'+c
            coeff[key]=[]
            for s in [0,1]:
                v=[decode(nodes[j][key][s])/(2 if j in (0,33) else 1) for j in range(34)]
                out=[]
                for k in range(34):
                    z=sum(y*(R(k*j)/33).cos_pi() for j,y in enumerate(v))*(1 if k in (0,33) else 2)/33
                    n=int((z*unit+R('.5')).mid().floor().unique_fmpz())
                    check(abs(z*unit-n)<1,'DCT')
                    out.append(n)
                coeff[key].append(out)
    test={d['spin']:d for d in map(json.loads,open('spins.jsonl')) if float(d['spin'])>=0}
    test.update(grid)
    residual={}
    for name,(u,v) in coeff.items():
        high=R(0)
        for d in test.values():
            if name not in d:continue
            t=4*R(d['spin']).atanh()/R(1999).log()-1
            r,s=C(0),C(0)
            for x,y in reversed(list(zip(u[1:],v[1:]))):r,s=C(x,y)+2*t*r-s,r
            f=(C(u[0],v[0])+t*r-s)/unit
            high=max(high,mag(f-C(*map(decode,d[name][:2]))))
        residual[name]=int((high*10**22).ceil().unique_fmpz())
    record=dict(coeff=coeff,links=links,residual=residual)
    for name in ['plain','robust']:
        try:record[name]=analyze(coeff,name=='robust')
        except ArithmeticError as ex:record[name]=str(ex)
    print(json.dumps(record,sort_keys=True))
if __name__=='__main__':main()
