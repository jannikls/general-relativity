"""Cross-check the imported tables, Lean proof, mutants, and latitude output."""
from verify import *
from mklean import render
import csv,ast
def publish(path,text):
    if '--emit' in sys.argv:Path(path).write_text(text)
    else:assert Path(path).read_text()==text,path
def proof(rows):
    assert Path('lean/Bridge.lean').read_text()==render(rows)
    base=Path('logs/base.log').read_text()+Path('logs/barrier.log').read_text()+Path('logs/comparison.log').read_text()
    run=Path('logs/lean.log').read_text()+Path('logs/third.log').read_text()
    for s in (base,run):
        assert 'Lean (version 4.37.1,' in s and 'sorryAx' not in s
        assert not re.search(r'^\S+\.lean:\d+:\d+: (error|warning):',s,re.M)
    for f in [*Path('lean').glob('*.lean'),Path('src/mutate.py'),Path('src/formal.sh'),Path('src/third.sh')]:
        assert f'{sha(f)}  {f.name}\n' in base+run
        if f.suffix=='.lean':assert not re.search(r'\b(sorry|admit|native_decide|axiom)\b',f.read_text())
    for name in [*('Bridge.'+t for t in ('exactThird','crossingFloor','transfer','kinetic','thermalScale','signs','direct','low','backward','barrier','polarBound','localToPanels','bridge','third','allDomains','expanded','continuum','allLatitudes')),'FiniteSpin.newCover','Endpoint.unified','HalfSpin.oneChain',
                 *['Previous.'+t for t in ['chartLeft','fromPanels','partition','pocket','quartic','latitude','interior','leftSign','exteriorWeight','bridge','allDomains','expanded','continuum']]]:
        assert f"'{name}' depends on axioms: [propext, Classical.choice, Quot.sound]" in base+run,name
    seen={}
    for l in run.splitlines():
        if not l.startswith('MUTANT_REJECTED '):continue
        _,j,h,s=l.split(' ',3)
        m=re.fullmatch(r"('.*?') -> ('.*?') Mut(\d+)\.lean:\d+:\d+: error: .*",s)
        assert m and int(j)==int(m[3])
        a,b=ast.literal_eval(m[1]),ast.literal_eval(m[2])
        assert a!=b and render(rows).count(a)==1
        assert hashlib.sha256(render(rows).replace(a,b).encode()).hexdigest()==h
        seen[int(j)]=h
    assert sorted(seen)==list(range(30)) and len(set(seen.values()))==30
    print('PASS source hashes, Lean 4.37.1, axiom reports, 30 distinct proof rejections')
def leanrows(name):
    txt=Path('lean',name+'.lean').read_text()
    return [list(map(int,r.split(','))) for r in re.findall(r'⟨(\d+(?:, \d+){7})⟩',txt)]
def chain(entries):
    rows=[r for r,z in entries]
    assert rows==leanrows('Bridge')
    current=Q(12,37)
    out=['index,source,left,right,right_closed,gain_micro,direct_micro,group_micro,rest_micro,tails_micro,credit_micro,floor_micro']
    weakest=(10**20,None,None)
    def push(src,a,b,f,d,h,p,t,c,n):
        nonlocal current,weakest
        assert current==a<b<=1 and n==f-d-h-p-t+c and min(f,d,h,p,t,c)>=0 and n>=13296,(src,a,b,current)
        out.append(','.join(map(str,[len(out),src,a,b,int(b!=1),f,d,h,p,t,c,n])))
        current=b
        weakest=min(weakest,(n,a,b))
    table=[]
    for l,r,f,d,h,p,t,n in rows:
        push('Bridge',spin(r),spin(l),f,d,h,p,t,0,n)
        table.append('| '+' | '.join([str(spin(r)),str(spin(l)),*[f'{x/1e6:.6f}' for x in [f,d,h,p,t]],f'**{n/1e6:.6f}**'])+' |')
    assert current==Q(135,377)
    data=list(csv.reader(open('data/previous.csv')))
    assert ','.join(data.pop(0))==out[0]
    prior=sum((leanrows(name)for name in ['Previous','Middle','Joined','Half','Merger','Numbers','Endpoint']),[])
    assert len(prior)==len(data)==300,len(prior)
    for j,(row,ref) in enumerate(zip(data,prior)):
        assert int(row[0])==j+1
        src=row[1];a,b=map(Q,row[2:4])
        assert int(row[4])==int(j<299)==int(b<1)
        f,d,h,p,t,c,n=map(int,row[5:])
        l,r,F,D,H,P,T,N=ref
        assert [f,d,h,p,t,n-c]==[F,D,H,P,T,N]
        if j<26:
            assert src==('Previous' if j<10 else 'Middle' if j<18 else 'Lower') and c==0
            assert (a,b)==(spin(r),min(Q(1,2),spin(l)))
        else:
            assert (a,b)==(max(Q(1,2),spin(2000*r)),spin(2000*l))
            assert src==('Cap' if j>=296 else 'Upper+credit' if j>=284 else 'Upper')
            credit,nano={1030:(315470,131286),1020:(532725,123486),1010:(1135447,115827),1000:(4289319,108308)}.get(l,(6500,49000) if r<=1160 else (0,0))
            assert c==credit and (r*r-10**6)**2*c<=16000000000*nano
        push(src,a,b,f,d,h,p,t,c,n)
    assert len(out)==311 and current==1 and weakest==(13296,Q(80,89),Q(31800,35281))
    publish('data/cover.csv','\n'.join(out)+'\n')
    print('PASS 310 rational rows including 300 prior budgets, 16 credits, final edge open, minimum',*weakest)
    publish('COVER_TABLE.md',r'''# Closed bridge and full cover

The ten rows run in increasing spin. In the coordinate $z=(1+\sqrt{1-a^2})/a$ they run from $6$ down to $27/5$ in steps of $3/50$. [Lean](lean/Bridge.lean) checks the rows in chart units of $1/2000000$ and budget units of $10^{-6}$.

| Left spin | Right spin | Gain | Direct | Grouped | Other finite | Exterior | Floor |
|---:|---:|---:|---:|---:|---:|---:|---:|
'''+'\n'.join(table)+r'''

Each row uses the **gain and grouped loss from the same limiting region**. The other three charges are uniform. Every other region has at least this much gain minus grouped loss. A row’s gain column alone need not hold near the axis. The first two columns are closed endpoints. The third row contains $1/3$ strictly inside it.

## Latitude check

The [zone pairs](data/ledger.json) run from the equator to the axis. The [full panel ledger](data/latitude.csv) gives the smaller lower gain, larger regional charge and resulting net on each closed panel $[j\pi/512,(j+1)\pi/512]$. The next table shows the effect of replacing a single worst-case group charge with the regional estimates. Both columns use the same direct calculation.

| Left spin | Minimum gain minus global losses | Minimum after pairing | Limiting panel |
|---:|---:|---:|---:|
'''+'\n'.join(f'| {spin(r[1])} | {(min(g for g,h in z)-z[0][1]-r[3]-r[5]-r[6])/1e6:.6f} | {r[-1]/1e6:.6f} | {j} |'for (r,z),j in zip(entries,profiles(entries)))+r'''

## Full chain

The [310-row table](data/cover.csv) preserves the prior credits. The overlap around $1/2$ is cut at exactly $1/2$. Only the final right endpoint is open. The weakest row remains $[80/89,31800/35281]$ with floor **0.013296**.
''')
def profiles(entries):
    pts=list(csv.DictReader(open('data/latitude.csv')))
    assert len(pts)==2560
    indices=[]
    for i,(l,r) in enumerate(deck.spans()):
        block=pts[i*256:(i+1)*256]
        row,z=entries[9-i]
        assert [int(v['latitude_index']) for v in block]==list(range(256))
        assert all(int(v['chart_left'])==l for v in block)
        gain=[int(v['retained_gain_micro']) for v in block]
        net=[int(v['net_micro']) for v in block]
        assert min(net)==row[-1]
        for j,t in enumerate(block):
            k=zone(j)
            assert int(t['zone'])==k and int(t['group_upper_micro'])==z[k][1]
            assert net[j]==gain[j]-z[k][1]-row[3]-row[5]-row[6]
        for k in range(7):
            assert min(gain[j]for j in range(256)if zone(j)==k)==z[k][0]
        print('chart',l,'least gain, weakest panel, first, last',min(gain),net.index(min(net)),gain[0],gain[-1])
        indices.append(net.index(min(net)))
    return indices[::-1]
if __name__=='__main__':
    entries=json.loads(Path('data/ledger.json').read_text())
    if '--tables' not in sys.argv:proof(entries)
    chain(entries)
