import sys,json,csv,hashlib
from decimal import Decimal as D
from pathlib import Path
def read(n):return list(csv.DictReader(open('data/'+n+'.csv')))
systems={r['id']:r for r in read('cases')}
k=lambda r:(r['id'],int(r['m']),r['alpha'])
seed={k(r):r for r in read('all')+read('tiles')}
def parse(path):
 rows=[json.loads(line) for line in open(path).read().splitlines()[1:]]
 assert not any('fail' in r for r in rows)
 d={(k(r),r['bits']):r for r in rows}
 assert len(d)==len(rows)
 return d
for tag in ['all','strip','extra_strip','dd_strip','tiles']:
 ref=parse('logs/runA_'+tag+'.jsonl')
 live=parse(sys.argv[1]+'/'+tag+'.jsonl') if len(sys.argv)>1 else ref
 assert sorted(live)==sorted(ref)
 diffs=0
 for (key,bits),r in sorted(live.items()):
    i,m,alpha=key; d=systems[i];s=seed[key]; q=ref[key,bits]
    assert 0<D(r['ratio_bound'])<D('.95')
    assert r['N']==q['N']
    if tag=='all':
        assert (r['label'],r['decision'])==(q['label'],q['decision'])
        for z in ('Re','Im'):assert abs(D(r[z])-D(q[z]))<min(D(r['radius']),D(q['radius']))
    else:assert (q['width_divisor'],q['wi_floor'])==(r['width_divisor'],r['wi_floor'])
    diffs+=any(r.get(f)!=q.get(f) for f in ('Re','Im','radius','alpha_radius','ratio_bound'))
    print(i,m,bits,d['M'],d['a'],d['years'],d['delta'],alpha,s['nuR'],s['nuI'],r.get('Re','0'),r.get('Im',r.get('wi_floor')),r.get('radius','0'),r.get('decision','strip'))
 print('matched',tag,len(live),'enclosure string differences',diffs,file=sys.stderr)
