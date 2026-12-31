"""Offline certificate replay from the distribution root. No network access."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, ast, io, contextlib, re, sys, subprocess, os
assert __debug__
root=Path(__file__).resolve().parent
os.chdir(root)
def sha(b):return hashlib.sha256(b).hexdigest()
def ball(v):
    if not v.startswith('['):return Q(v),Q(v)
    assert v.endswith(']')
    a,e=map(Q,v[1:-1].split(' +/- '))
    assert e>=0
    return a-e,a+e
def common(values):
    lo,hi=max(a for a,b in values),min(b for a,b in values)
    assert lo<=hi
    return lo,hi
def numerical():
    table=dict(x.split('\t') for x in Path('block/intervals.tsv').read_text().splitlines())
    assert len(table)==108
    bins={k:[ball(v)] for k,v in table.items()}
    new={}
    for i in [1,2,3]:
        s=Path(f'records/platform{i}.txt').read_text()
        assert 0<int(re.search(r'peak_rss_bytes (\d+)',s)[1])<8000000000
        hashes=re.findall(r'^([\da-f]{64})  (\S+)$',s,re.M)
        assert {k for d,k in hashes}==set('cutoff/bridge.cpp block/arb.cpp block/cases.dat block/intervals.tsv block/soft.cpp block/soft.dat block/toron.hpp'.split())
        drivers=re.findall(r'^original driver ([0-9a-f]{64})  (\S+)$',s,re.M)
        assert [k for d,k in drivers]==['cutoff/run.sh','block/run.sh','block/soft.sh']
        if i==1: recorded_drivers=drivers
        assert drivers==recorded_drivers
        for d,k in hashes:assert sha(Path(k).read_bytes())==d
        parts=re.split(r'^GROUP (\w+)\n',s,flags=re.M)
        assert parts[1::2]==['cutoff','primary','40','32']
        for tag,chunk in zip(parts[1::2],parts[2::2]):
            runs=re.findall(r'^BEGIN (\w+) (\d+)\n(.*?)^END \1 \2$',chunk,re.S|re.M)
            assert [(x,y) for x,y,_ in runs]==[(x,y) for x in ('release','sanitize') for y in ('256','512')]
            for mode,bits,a in runs:
                if tag=='cutoff':
                    assert a==Path('records/cutoff.txt').read_text()+'REJECT nominal minimum\nREJECT false halving\nREJECT normalization\n'
                    continue
                assert a.startswith('FLINT ') and a.splitlines()[0].endswith('prec='+bits)
                data=[line.split('\t') for line in a.splitlines()[1:]]
                keys=list(table)[:99] if tag=='primary' else [k.replace('flat32','flat'+tag) for k in list(table)[99:]]
                assert [x[0] for x in data]==keys
                for k,v in data:
                    lo,hi=ball(v)
                    assert hi-lo<max(abs(lo),1)*Q(1,10**(44 if bits=='256' else 95))
                    (new if tag=='40' else bins).setdefault(k,[]).append((lo,hi))
    assert len(new)==9 and all(len(v)==12 for v in new.values())
    assert all(len(v)==13 for v in bins.values())
    for bits in (256,512):
        s=Path(f'records/waves{bits}.txt').read_text()
        assert f'PASS independent real-q {bits}' in s and 'n 40 points 64000' in s
        vals=re.findall(r'^(soft\.SU\d\.(?:mean|rms)) (\[.*\])$',s,re.M)
        assert len(vals)==4
        for k,v in vals:new[k].append(ball(v))
    base={k:common(v) for k,v in bins.items()}
    grid={k:common(v) for k,v in new.items()}
    print('108 reference and 9 refined fields intersect across all 12 configurations')
    for line in Path('block/exact.txt').read_text().splitlines():
        name,t,c,z,det,w,k2,k3=line.split()
        assert int(det)>0
        for tag,x in zip(('tree','C','Z','SU2','SU3'),(t,c,z,k2,k3)):
            lo,hi=base[name+'.'+tag]
            assert lo<=Q(x)<=hi
        for n,k in [(2,k2),(3,k3)]:
            v=int(w) or int(name[0])*int(name[1])*int(name[2])
            assert (n*n*Q(z)-Q(n*n-2,4)*Q(c))/v==Q(k)
    r=Q(14,5)
    for n,left,right,err in [(2,-774288301,-774287903,198752),(3,-1924440396,-1924439395,500184)]:
        k='soft.SU'+str(n)+'.'
        a,b=grid[k+'mean']
        u,v=grid[k+'rms']
        ratio=(r**32-1)/(4000*(r**40-1))
        assert v*ratio<err*Q(1,10**12)
        for tag,l,h in [('lower',a-v*ratio,b-u*ratio),('upper',a+u*ratio,b+v*ratio)]:
            common([grid[k+tag],(l,h)])
        assert (a-v*ratio)*10**9//1==left
        assert -((-(b+v*ratio)*10**9)//1)==right
        assert base[k+'lower'][1]<a-v*ratio<b+v*ratio<base[k+'upper'][0]
        print('SU',n,'outward interval in units 1e-9',left,right)
    print('12 matching cutoff runs, 36 rejected numerical controls')
def proofs():
    rec=Path('records/proofs.txt').read_text()
    assert rec.startswith('58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf\nLean (version 4.37.1,')
    assert rec.count('REJECT ')==33
    tests=next(ast.literal_eval(t.value) for t in ast.parse(Path('formal/test.py').read_text()).body
               if isinstance(t,ast.Assign) and getattr(t.targets[0],'id',None)=='tests')
    names=[]
    for f in ('Strip','Cutoff'):
        src=Path('formal/'+f+'.lean').read_text()
        theorems=re.findall(r'^theorem (\w+)',src,re.M)
        assert f'PASS {f} {sha(src.encode())} {len(theorems)} theorems' in rec
        mut=tests if f=='Strip' else [tuple(l[10:].split('|')) for l in src.splitlines() if l.startswith('-- change ')]
        assert theorems==[t[0] for t in mut]
        names+=theorems
        for name,x,y in mut:
            i=src.index('theorem '+name+' ')
            j=src.index(':=',i)
            assert src[i:j].count(x)==1
            alt=src[:i]+src[i:j].replace(x,y)+src[j:]
            line=int(re.search('REJECT '+name+' '+sha(alt.encode())+r' error line (\d+)',rec)[1])
            assert src[:i].count('\n')+1<=line<=src[:src.index('\n\n',j)].count('\n')+1
    assert len(names)==33
    reports=[l for l in rec.splitlines() if l.startswith("'Bridge.")]
    assert len(reports)==34
    for name,l in zip(['Q']+names,reports):
        assert l.startswith("'Bridge."+name+"' ")
        if 'does not depend on any axioms' not in l:
            assert set(l.split('[')[1].split(']')[0].split(', '))<={'Classical.choice','Quot.sound','propext'}
    print('Proof receipts, dependencies and 33 statement rejection hashes verified')
def exact():
    os.chdir('block')
    sys.path.insert(0,str(root/'block'))
    import perturb,soft,crosscheck
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream): data=perturb.make()
    assert Path('cases.dat').read_text()==data
    assert Path('exact.txt').read_text()==stream.getvalue()
    assert Path('soft.dat').read_text()==soft.coefficients()
    soft.det_check()
    crosscheck.run()
    os.chdir(root)
    for p in ['cutoff/algebra','cutoff/auxiliary','cutoff/exact','checks/check','checks/color','checks/controls']:
        subprocess.run([sys.executable,'-B',root/(p+'.py')],cwd='block' if p.startswith('checks') else '.',check=True)
    sys.path.insert(0,str(root/'checks'))
    os.chdir('block')
    import waves
    waves.generate()
    os.chdir(root)
if __name__=='__main__':
    numerical()
    proofs()
    exact()
    print('PASS')

