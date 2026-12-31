"""Verify the stored partitions, run records, negative suites and source bindings.
Run from the root of a fresh extraction. Recompute the signs separately.
"""
from pathlib import Path
import ast, hashlib, math, re, subprocess, sys, tempfile
from decimal import Decimal, localcontext
def need(test, detail):
    if not test:
        raise ValueError(detail)
def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def run(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)
def python(*args):
    return [sys.executable,'-B']+['-O']*sys.flags.optimize+list(args)
def positive(strings,n):
    vals=[float.fromhex(x) for x in strings]
    need(len(vals)==n and all(math.isfinite(x) and x>0 for x in vals),'finite positive margins')
    return vals
def ball(data,key):
    found=re.findall('^'+key+r' \[([^ ]+) \+/- ([^]]+)\]$',data,re.M)
    need(len(found)==2,key)
    for v,r in found:
        c,d=Decimal(v),Decimal(r)
        need(c.is_finite() and d.is_finite() and d>=0,key)
        with localcontext() as ctx:
            ctx.prec=100
            lo,hi=c-d,c+d
        yield lo,hi
def trial(raw):
    need(raw.count('PASS negative below -1/10')==2,'trial')
    for lo,hi in ball(raw,'scaled_bulk'):
        need(Decimal('-.164986301995952550')<lo<=hi<Decimal('-.164986301995952549'),'trial value')
    for lo,hi in ball(raw,'trial_root'):
        need(Decimal('.49245103939055070')<lo<=hi<Decimal('.492451039390551'),'root')
    for key in ('constant','quadratic','horizon'):
        for lo,hi in ball(raw,key):
            need(lo>0 if key=='constant' else hi<0 if key=='quadratic' else lo>Decimal('.499'),key)
def low(raw):
    need(raw.count('TOTAL tested=142693 accepted=71889 outside=67 failed=0')==2,'low totals')
    need(raw.count('leaves=256 failed=0')==10,'angular')
    need(raw.count('failed=0 depth=')==36,'slabs')
    positive(re.findall(r'(?:lower|min_pivot)_down=(\S+)',raw),46)
    for p in (256,512):
        need(raw.count(f'bits={p} threads=2 target=1/1000000')==1,p)
    for s,k in [(1,(51353,25856,25)),(-1,(49260,24808,28)),(0,(42080,21225,14))]:
        a=re.findall(r'^sign='+str(s)+r' slab=(\d+) tested=(\d+) accepted=(\d+) outside=(\d+) failed=0',raw,re.M)
        need(len(a)==12,s)
        for group in (a[:6],a[6:]):
            need([int(x[0]) for x in group]==list(range(6)),s)
            need(tuple(sum(int(x[i]) for x in group) for i in range(1,4))==k,s)
def general(raw):
    need(raw.count('TOTAL tested=24576 accepted=24576 failed=0')==2,'cube totals')
    need(raw.count('failed=0 depth=0 margin_down ')==4,'branches')
    for line in raw.splitlines():
        if line.startswith('branch='):
            floors=positive(line.split('margin_down ')[1].split(),10)
            need(all(a>b for a,b in zip(floors,[.0144,1.99,5.53,5.72,29.26,3.99,.236,.486,13.46,15.58])),line)
            if line.startswith('branch=2 '):need(floors[0]>.0468,line)
def tails(raw):
    positive(re.findall(r'margin_down=(\S+)',raw),28)
    need(raw.count('PASS tails')==2,'tails')
def check():
    root=Path('certificates')
    hosts=('arm','linux-a','linux-b')
    for host in hosts:
        for p in (256,512):
            d=root/host
            need(sha(d/f'{p}.tree')=='b843aeb6820e134cb7314068ead02def444ae5ffdba8f049c4a93bdb7d085a5a',host)
            need(sha(d/f'{p}.forest')=='6d00d1c9f5e73ec60a515f72e23523f6602b5ec4dc29c9d1b34a7471892f0610',host)
    run(python('numeric/treecheck.py',root))
    run(python('numeric/forest.py','.'))
    for mode in ('default','release','sanitize'):
        for host in hosts if mode=='default' else ('arm','linux-b'):
            d=root/host if mode=='default' else root/'builds'/(host+'-'+mode)
            for name,test in [('cover',low),('certify',general),('old_trial',trial),('tails',tails)]:
                raw=(d/(name+'.log')).read_text()
                need(raw.endswith('PASS\n') and 'invalid precision rejected' in raw,name)
                flags={'default':'-O3','release':'-O3 -DNDEBUG','sanitize':'-fsanitize=address,undefined'}
                need(flags[mode] in raw,mode)
                deps=[name]+{'tails':['certify'],'old_trial':['cover']}.get(name,[])
                for dep in deps:
                    filename=dep+'.cpp'
                    need(sha(Path('numeric')/filename)+'  '+filename in raw,filename)
                for p in (256,512):
                    need(re.search(r'(?:precision|bits|prec)='+str(p)+' ',raw),p)
                test(raw)
            print('PASS',mode,host,'both precisions')
    extended=(root/'extended.log').read_text()
    low(extended)
    need(extended.count(sha(root/'arm/256.tree'))==2,'extended tree')
    need(extended.endswith('PASS\n'),'extended status')
    for part,size,num in [('low',105,34),('bands',128,48)]:
        src=Path('formal')/part
        logs=root/'formal'/part
        first=part=='low'
        positivefile='Certificate.lean' if first else 'Bands.lean'
        main=(src/positivefile).read_text()
        names=re.findall(r'^theorem (\w+)',main,re.M)
        need(len(set(names))==len(names)==size,part)
        need(not re.search(r'\b(sorry|axiom|admit|unsafe|sorryAx|native_decide)\b',main),part)
        report=(logs/'result.log').read_text()
        need(report.endswith('PASS\n') and sha(src/positivefile) in report,part)
        axs=(logs/('audit.log' if first else 'axioms.log')).read_text().splitlines()
        env=axs[:2] if first else report.splitlines()[:2]
        need('version 4.37.1,' in env[0] and env[1]=='58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf','environment')
        need(axs[2 if first else 0:]==["'KN."+n+"' depends on axioms: [propext, Classical.choice, Quot.sound]" for n in names],part)
        neg=(logs/('mutations.log' if first else 'negative.log')).read_text()
        lines=sorted(map(int,re.findall(r'^(?:Mutated|Mutants)\.lean:(\d+):\d+: error: unsolved goals',neg,re.M)))
        need(neg.count('error:')==len(lines)==num,part)
        ext=(logs/'extra.log').read_text()
        if first:
            need(lines==list(range(3,37)),'mutation lines')
            need('All 8 target blocks rejected' in ext and 'Live sorry test rejected' in ext,'extra low')
            need(len((src/'edits.tsv').read_text().splitlines())==34,'low edits')
            with tempfile.TemporaryDirectory() as tmp:
                run(['awk','-f',(src/'generate.awk').resolve(),(src/'edits.tsv').resolve(),(src/positivefile).resolve()],cwd=tmp)
                for name in ['Mutated.lean','Witness.lean']:
                    need(sha(Path(tmp)/name) in report,name)
        else:
            need('PASS four parametric failures' in ext and 'rejected truncated suite' in ext and 'PASS extra Lean checks' in ext,part)
            need(ext.count('⊢ False')==6 and ext.count("'Disproofs.")==48,part)
            need(not (logs/'positive.log').read_bytes() and not (logs/'disproofs.log').read_bytes(),part)
            edits=[e.split('\t') for e in (src/'edits.tsv').read_text().splitlines()]
            need(lines==[int(e[0]) for e in edits],'band edits')
            for name in ['Mutants.lean','Disproofs.lean']:
                need(re.findall(r'^theorem (\w+)',(src/name).read_text(),re.M)==[e[1] for e in edits],name)
            with tempfile.TemporaryDirectory() as tmp:
                (Path(tmp)/positivefile).write_text(main)
                run(python(src/'mutations.py',tmp),stdout=subprocess.PIPE)
                for name in ['Disproofs.lean','Axioms.lean','Mutants.lean','edits.tsv']:
                    need(sha(Path(tmp)/name)==sha(src/name) and sha(src/name) in report,name)
        print('PASS',part,size,'ordered theorem dependencies')
    base=root/'independent'
    def read(name):return (base/(name+'.log')).read_text()
    need('PASS symbolic verification' in read('algebra'),'algebra')
    nums=ast.literal_eval(read('coeff').split('PASS ')[1])
    need(len(nums)==10 and all(0<=v<3.191e-55 for v in nums),'low coefficients')
    mixed=read('mixed').splitlines()[-1]
    need(mixed.startswith('244 points 732 comparisons, worst relative error ') and 0<=float(mixed.split()[-1])<4e-55,'mixed')
    need('positive minors 63' in read('angular'),'minors')
    need('direct bulk challenges 2394795' in read('bulk'),'samples')
    need(sum(map(int,re.findall('zero-frequency tests ([0-9]+)',read('bulk'))))==478959,'stationary')
    need('PASS 14 whole-range rational checks' in read('tail_bounds'),'exact tails')
    dr=read('direct').splitlines()
    need(len(dr)==3 and dr[0].startswith('direct derivatives 160 outer 37 maximum scaled errors ') and dr[-1]=='PASS independent radial checks','radial')
    errs=list(map(float,dr[0].split()[8:]))
    need(len(errs)==8 and all(math.isfinite(x) and 0<=x<2.394e-58 for x in errs),'discrepancies')
    for prec in (256,512):
        pts=read('points-'+str(prec))
        errs=ast.literal_eval(pts.split('column error bounds ')[1].splitlines()[0])
        need('PASS 160 tuples, 37 outer' in pts and 'PASS separate trial enclosure' in pts,prec)
        need(len(errs)==8 and max(errs)==errs[5] and all(0<=x<2.394e-58 for x in errs),prec)
        need('PASS independent enclosure' in read('boxes-'+str(prec)),prec)
    print('PASS stored evidence, optimization',sys.flags.optimize)
if __name__=='__main__':check()
