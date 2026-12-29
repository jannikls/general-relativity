"""tube membership and interval residuals at the independent test spins."""
from proof import *
def verify():
    if not __debug__: raise RuntimeError('Assertions required')
    ctx.prec=540;ctx.threads=1
    points={p.stem:json.loads(p.read_bytes()) for p in Path('records/targets').glob('*.jsonl')}
    check(len(points)==32,'target count')
    coeff=json.loads(Path('records/proof/dct.jsonl').read_bytes())['coeff']
    path=list(csv.reader(open('line/path0.csv')))
    result={}
    for spin,d in sorted(points.items()):
        check(spin==d['spin'],'key')
        z=R(spin)
        idx=next(j for j,r in enumerate(path) if z>R(r[0])/10**10 and z<R(r[1])/10**10)
        row=path[idx]
        ctx.prec=128
        a=(R(int(row[0])+int(row[1]))/(2*10**10)).mid()
        w,E,p,q,g=[C(*row[i:i+2]).mid() for i in range(5,15,2)]
        r,t=[R(s).mid() for s in row[15:17]]
        exact=C(*map(decode,d['w'][:2]))
        ev=eig(2,z*exact,34,1)[0][0]
        dw=exact-w-p*(z-a)
        loss=max(mag(dw)/r,mag(ev-E-q*(z-a)-g*dw)/t)
        check(loss<1,'tube membership',z)
        ctx.prec=540
        x=4*z.atanh()/R(1999).log()-1
        tv=[R(1),x]
        for j in range(2,34):tv.append(2*x*tv[-1]-tv[-2])
        err={}
        for name,(u,v) in coeff.items():
            f=sum(C(a,b)*y for a,b,y in zip(u,v,tv))/unit
            err[name]=int((mag(f-C(*map(decode,d[name][:2])))*10**22).ceil().unique_fmpz())
        result[spin]=dict(index=idx,ratio_ppm=int((loss.upper()*10**6).ceil().unique_fmpz()),residual=err)
    print(json.dumps(result,sort_keys=True))
if __name__=='__main__':verify()
