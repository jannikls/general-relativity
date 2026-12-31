"""Cross-run comparison of serialized midpoints. Run beside all host JSONL files."""
from decimal import Decimal as D, getcontext
import json
from flint import arb, ctx
ctx.threads=1
getcontext().prec=90
hosts=['runA','runB','runC']
def read(h,name,b):
    a=[json.loads(line) for line in open(h+'-'+name+'.jsonl')]
    key='bits' if name=='balls' else 'prec'
    size=135 if name=='balls' else 132
    expected={(prec,i) for prec in (256,512) for i in range(size)}
    if not (len(a)==len(expected) and {(r[key],r['i']) for r in a}==expected):
        raise AssertionError((h,name))
    return {i['i']:i for i in a if i[key]==b}
for b in (256,512):
    ctx.prec=b
    samples=[]
    for h in hosts:
        balls=read(h,'balls',b)
        if not (sorted(balls)==list(range(135))):
            raise AssertionError('sorted(balls)==list(range(135))')
        for t in balls.values():
            i=t['i']
            keys=['endH','endI','transfer']
            if i<128 or i>=132: keys+=['skew','orbit']
            for k in keys:
                residual=arb(t[k])
                if not (residual.contains(0) and abs(residual)<arb(2)**(40-b)):
                    raise AssertionError((h,b,i,k))
            if not (arb(t['ratio']).overlaps(arb(t['target']))):
                raise AssertionError((h,b,i))
            if i<128:
                if not (all(arb(t[k])>0 for k in ('N','W2_min','W2_gap_per_out2'))):
                    raise AssertionError((h,b,i))
        print(h,b,'balls',len(balls),'peak RSS',max(r['rss'] for r in balls.values()))
        for name in ['scatter','improved']:
            a=read(h,name,b)
            if not (sorted(a)==list(range(132))):
                raise AssertionError('sorted(a)==list(range(132))')
            m=[a[i] for i in range(128)]
            bad=[i for i in range(128) if not max(abs(D(a[i][k])) for k in ['flux','thermal']) < D('1e-27')]
            print(h,b,name,'under target',bad,'peak RSS',max(r['rss'] for r in a.values()))
            if name=='scatter': continue
            if not (not bad):
                raise AssertionError('not bad')
            for i,r in a.items():
                Tp,Tx,R=map(D,(r['Tph'],r['Tx'],r['ratio']))
                if not (max(abs(D(r[k])) for k in ('thermal','Jx'))<D('1e-27')):
                    raise AssertionError((h,b,i))
                if not (abs(Tx/(Tp*R)-1)<D('1e-45')):
                    raise AssertionError((h,b,i))
                if not (abs(arb(str(R))/arb(balls[i]['ratio'])-1)<arb('1e-45')):
                    raise AssertionError((h,b,i))
                if not (0<Tx<=1 and (Tp>0 if i<128 or i==130 else Tp<0)):
                    raise AssertionError((h,b,i))
                if i<128:
                    if not (Tp<=1 and D(r['wr'])>=1 and D(r['cc'])>0):
                        raise AssertionError((h,b,i))
            samples.append(a)
            for tag in ['K','R','B','E','m','all']:
                rows= m if tag=='all' else [r for r in a.values() if r['tag']==tag]
                keys=['thermal','Jx'] if tag=='m' else ['thermal','flux','Jx']
                print(' ',tag,len(rows),*(f"{key} {max(abs(D(r[key])) for r in rows):.4E}" for key in keys))
            print(' min N, W²/b², Tphys, Tx',*(min(D(r[k]) for r in m) for k in ['N','wr','Tph','Tx']))
            for k in ['Tph','Tx','wr','N']:
                if not (all(D(r[k])>0 for r in m)):
                    raise AssertionError('all(D(r[k])>0 for r in m)')
            print(' overshoots',*(max(D(r[k])-1 for r in m) for k in ['Tph','Tx']),'W shortfall',max(1-D(r['wr']) for r in m))
            print('m signs',[D(a[i]['Tph'])>0 for i in range(128,132)])
            if b==512:
                low=read(h,'improved',256)
                print(' precision discrepancy',*(f"{k} {max(abs(D(a[i][k])/D(low[i][k])-1) for i in a):.4E}" for k in ['Tph','Tx','wr']))
    for k in ['Tph','Tx','wr','ratio']:
        print('host spread vs primary',b,k,max(abs(D(a[i][k])/D(samples[0][i][k])-1) for a in samples for i in a))
print('PASS')
