"""Bundle-level consistency checks. No external dependencies."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import json,re,csv
def read(name):return Path(name).read_text().splitlines()
def tsv(f):
    with open('data/'+f+'.tsv') as inp:return list(csv.DictReader(inp,delimiter='\t'))
def check():
    records=json.load(open('data/screens.json'))
    primes=(1000000007,1000000009,998244353)
    extra={}
    for host,seed in [('repeat',67291),('seed73',67752),('seed37',68213)]:
        lines=iter(read('logs/'+host+'.mod')[2:])
        for p in primes:
            line=next(lines)
            assert line==f'prime {p} seed {seed} sectors {len(records)}'
            for z in records:
                w,m,b,n,F,A,other=map(int,next(lines).split())
                assert [w,m,b,n]==[z[t] for t in ('w','m','b','n')]
                assert F==int(z['fourth']['det'])%p!=0 and A==int(z['augmented']['det'])%p!=0
                assert 0<other<p
                extra.setdefault((w,m,b,p),set()).add(other)
            line=next(lines)
            assert line=='PASS lower 72 weight16 148 archived and reversed fresh'
        assert not list(lines)
    assert all(len(s)==3 for s in extra.values())
    print('PASS 3 hosts x 3 primes x',len(records),'representatives, both archived and fresh')
    th=[]
    for f in Path('lean').glob('*.lean'):
        text=f.read_text()
        assert not re.search(r'\b(sorry|axiom|admit|sorryAx|native_decide|unsafe)\b',text)
        th.extend(re.findall('^theorem ([^ ]+)',text,re.M))
    ax=[s.split("'")[1].removeprefix('W16.') for s in read('logs/axioms.log')]
    assert len(set(th))==len(th)==500 and sorted(ax)==sorted(th)
    ids=[int(s.split()[0]) for s in read('lean/changes.tsv')]
    controls=read('lean/Controls.lean')
    mutants=read('lean/Mutations.lean')
    assert len(controls)==len(mutants)
    assert ids==[i for i,(x,y) in enumerate(zip(controls,mutants),1) if x!=y]
    assert all(controls[i-1].startswith('example : ') and mutants[i-1].startswith('example : ') for i in ids)
    rejections=read('logs/rejections.log')
    assert [int(s.split(':')[1]) for s in rejections if s.startswith('Mutations.lean:')]==ids
    assert rejections.count('is false')==len(ids)==64
    assert read('logs/lean.log')[-1]==f'{len(ids)} of {len(ids)} mutations rejected'
    print('PASS',len(th),'axiom reports,',len(ids),'paired rejections')
    ranks=tsv('ranks')
    assert [(int(t['m']),int(t['b'])) for t in ranks]==[(m,b) for m in range(3,9) for b in range(m+1)]
    assert all(t['dim']==t['fourth']==t['augmented'] for t in ranks)
    assert sum(int(t['plane']) for t in ranks)==140
    assert sum(int(t['dim']) for t in ranks)==148
    counts=tsv('counts')
    assert [(t['m'],t['b'],t['dim']) for t in counts if t['weight']=='16']==[
        (t['m'],t['b'],t['dim']) for t in ranks]
    for r in ranks:
        m,b,a,n=map(int,(r['m'],r['b'],r['a'],r['dim']))
        if n==0:continue
        z,=[s for s in records if (s['w'],s['m'],s['b'])==(16,m,min(a,b))]
        assert n==z['n'] and z['augmented']['old']==int(r['plane'])
        assert all(r['det_'+k]==z[k]['det'] for k in ('fourth','augmented'))
    assert sum(t['kind']=='added' for t in tsv('probes'))==8
    for name in ('expanded','export','obstruction'):assert read('logs/'+name+'.log')[-1]=='PASS'
    assert read('logs/recheck.log')[-1].startswith('PASS ')
    print('PASS weight 16, 39 sectors, 148 columns, 140 restricted rows and 8 additions')
    for f in Path('.').glob('*.md'):
        for link in re.findall(r'\]\(([^)]+)\)',f.read_text()):
            if not link.startswith(('https://','http://','#')) and link!='SHA256SUMS':
                assert Path(link.split('#')[0]).is_file(),(f,link)
    print('PASS local Markdown links')
if __name__=='__main__':check()
