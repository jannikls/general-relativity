"""Recheck the sealed data. Optional flags recompute certificates with installed dependencies."""
import argparse, ast, hashlib, json, os, re, subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE.")
os.chdir(Path(__file__).resolve().parent)
sys.dont_write_bytecode=True
from src.crosschecks import rational_checks

LOG=Path("certificates")
SRC = Path("src")
CORE = (SRC/"verify.cpp").read_bytes()
EXTRA = (SRC/"horizon.cpp").read_bytes().replace(b'#include "verify.cpp"',CORE)
LEAN = (SRC/"Proof.lean").read_text()
MUT = [dict(cross="event signs",sign="Euclidean slope",law="first law deficit",trace="Einstein crossing"),
       dict(sheet="sheet",mass="scalar mass",charge="Weyl charge",trace="pre-root")]
def sha(b):
    return hashlib.sha256(b).hexdigest()

def receipt(file,extra):
    rows=file.read_text().splitlines()
    assert rows[0]=='sha256 '+sha(EXTRA if extra else CORE)
    if '.B.' in file.name:
        cap=int(next(x.split()[1] for x in rows if x.startswith('cgroup.limit ')))
        peak=int(next(x.split()[1] for x in rows if x.startswith('cgroup.peak ')))
        assert 0<peak<=cap<2400000000
    commands=[x.strip() for x in rows if "max_child_MiB=" in x]
    assert len(commands)==22
    for j,mode in enumerate(('release','san')):
        compile_line=commands[j*11]
        assert ' -o '+mode+' 0 max_child_MiB=' in compile_line
        assert ('-O3 -DNDEBUG' if j==0 else '-fsanitize=address,undefined -fno-sanitize-recover=all') in compile_line
        for b,bits in enumerate((256,512)):
            i=j*11+1+b*5
            base='./'+mode+' '+str(bits)
            assert re.fullmatch(re.escape(base)+r' 0 max_child_MiB=[0-9.]+',commands[i])
            for k,(mut,why) in enumerate(MUT[extra].items(),1):
                assert re.fullmatch(re.escape(base+' '+mut)+r' 42 max_child_MiB=[0-9.]+ REJECT '+why,commands[i+k])
    return max(float(row.split('max_child_MiB=')[1].split()[0]) for row in commands)

def table(file):
    d={}
    for line in file.read_text().splitlines():
        k,a,b,e,display=line.split('\t')
        scale=Q(2)**int(e)
        l,u=int(a)*scale,int(b)*scale
        m,r=map(Q,display[1:-1].split(" +/- "))
        assert k not in d and m-r<=l<=u<=m+r,(file,k)
        assert (u-l)*2**16 < max(abs(l),abs(u)),(file,k)
        d[k]=(l,u)
    return d

def interval_checks(d,extra):
    def inside(k,l,h):
        assert Q(l)<d[k][0]<=d[k][1]<Q(h),(k,l,h)
    def rounded(key,v):
        r=Q("0.5e-"+str(len(v.split('.')[1])))
        inside(key,Q(v)-r,Q(v)+r)
    if extra:
        for i,vals in enumerate([
          ('1.901125298527051','-1.757332957339','13.225620589108','531.583457065106','83.480792766402','27.826930922134'),
          ('1.901707344086331','-1.732112808401','13.029462963931','531.552819414901','82.217464245157','27.405821415052')],1):
            n='S'+str(i)+'.'
            for key,v in zip(('rho','m2','S_unit','dS_dw_unit','S_dS','S_Nariai'),vals):
                rounded(n+key,v)
            inside(n+'132.trace',0,'0.003')
            inside(n+'133.trace','-0.005',0)
            inside(n+'qroot','0.24','0.25')
            inside(n+'w_zero_unit','-0.025','-0.024')
            inside(n+'w_critical','0.13','0.14')
            for k in d:
                if k.startswith(n) and k.endswith('.t'): inside(k,-2,0)
        return
    for k,v in [('U','0.515267023427701'),('tau','0.528508596258005'),
        ('Kmin','361.581777317117183400619632576863352416606'),
        ('Rmin','2.669117887941257'),('Kboost','7.532953694106608'),
        ('Rcore_div_R','0.589483472270881'),('coexist.f','0.977015874095925'),
        ('coexist.lambda','1.014442300530092'),('unitResponse','0.081865114042204'),
        ('S1.g','0.830085398872051'),('S2.g','0.885017974339525'),
        ('S1.lambda','0.245013440613022'),('S2.lambda','0.243045300155341')]:
        rounded(k,v)
    for k in d:
        if k.endswith('.trace'): inside(k,'0.08','0.3')
        if k.endswith('.t'): inside(k,-1,0)
        if k.endswith('.law'): inside(k,-1,0)
        if k.endswith('.Tnorm'): inside(k,'0.89','1.00001')
    for mass in (4,8,16,64,256,1024):
        for tag in ('FL','BR'):
            k=f'{tag}.{mass}.'
            inside(k+'x','0.9',1)
            inside(k+'p',0,1)
            assert d[k+'x']==d[k+'Sratio'] or max(d[k+'x'][0],d[k+'Sratio'][0])<=min(d[k+'x'][1],d[k+'Sratio'][1])
        inside(f'P.{mass}.logDeficit',-4*mass**2,-50)


def challenges(core,extra):
    shared={f"S{i}.{j}.{field}" for i in (1,2) for j in range(32,225,32)
            for field in ("h","t","trace")}
    assert core.keys() & extra.keys() == shared
    assert len(core.keys() | extra.keys()) == 316
    print("358 program-qualified results, 316 bare labels, 42 shared names")
    trials=[(core,False,'Kmin',48),(core,False,'Rmin',2),
            (core,False,'CH.C',10),(core,False,'coexist.f',Q(4,5)),
            (core,False,'BR.4.law',0),(core,False,'FL.8.innerS_over_pi',8),
            (core,False,'S2.256.trace',0),(core,False,'S1.g',-1),
            (extra,True,'S1.rho',1),(extra,True,'S2.m2',1),
            (extra,True,'S2.S_unit',3),(extra,True,'S1.S_Nariai',83),
            (extra,True,'S1.w_zero_unit',1),(extra,True,'S2.133.trace',0)]
    for d,flag,key,value in trials:
        assert key in d
        mutant={**d,key:(Q(value),Q(value))}
        try:
            interval_checks(mutant,flag)
            rational_checks(mutant,flag)
        except AssertionError: continue
        raise AssertionError('surviving mutation '+key)
    print(len(trials),"altered rows rejected without the manifest")


def lean_check(folder):
    s=(folder/'lean.log').read_text()
    clean,*blocks=s.split('MUTATION ')
    assert 'version 4.37.1,' in clean and 'Mathlib 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf' in clean
    assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',LEAN)
    assert 'warning:' not in clean and 'error:' not in clean and 'sorry' not in clean
    names=re.findall(r'^theorem (\w+)',LEAN,re.M)
    assert len(names)==clean.count('depends on axioms:')==33
    for n in names:assert "'CoreBounds."+n+"' depends on axioms: [propext, Classical.choice, Quot.sound]" in clean
    tree=ast.parse((SRC/'lean.py').read_text())
    changes=ast.literal_eval(next(t.value for t in tree.body if isinstance(t,ast.Assign) and getattr(t.targets[0],'id',None)=='changes'))
    assert len(changes)==len(blocks)==33
    assert sorted(n for n,_,_ in changes)==sorted(names)
    for i,((n,old,new),block) in enumerate(zip(changes,blocks)):
        assert block.splitlines()[0]==n+' '+old+' -> '+new+' exit 1'
        a=LEAN.index("theorem "+n+" ")
        b=LEAN.find("\ntheorem ",a)
        if b<0:b=len(LEAN)
        assert LEAN[a:b].count(old)==1 and old!=new
        loc=min(map(int,re.findall(fr'Mut{i}\.lean:(\d+):\d+: error',block)))
        assert LEAN[:a].count('\n')+1<=loc<=LEAN[:b].count('\n')+1
    assert s.strip().endswith("PASS 33 proofs 33 rejections")
    print("Lean declarations, axioms and 33 mutation locations checked")


parser=argparse.ArgumentParser(description=__doc__)
for flag in ('python','arb','lean','all'):
    parser.add_argument('--'+flag,action='store_true')
args=parser.parse_args()
for line in Path('SHA256SUMS').read_text().splitlines():
    digest,fn=line.split('  ',1)
    assert sha(Path(fn).read_bytes())==digest,fn
lean_check(LOG)
subprocess.run([sys.executable,'-B','src/pins.py'],check=True)
if args.python or args.all:
    for name in ['algebra','lapse','enclose','roots','independent']:
        data=subprocess.check_output([sys.executable,'-B',str(SRC/(name+'.py'))])
        assert data==(LOG/(name+'.log')).read_bytes(),name
        print(name,'recomputed',flush=True)
if args.lean or args.all:
    with tempfile.TemporaryDirectory() as d:
        Path(d,'Proof.lean').write_text(LEAN)
        subprocess.run([sys.executable,'-B',str((SRC/'lean.py').resolve())],cwd=d,check=True)
points={(u,k):Q(x) for u,k,x in re.findall(r'^POINT (\w+) (\S+) (\S+)$',(LOG/'independent.log').read_text(),re.M)}
assert len(points)==358
hits={}
for unit,extra in [('verify',False),('horizon',True)]:
    for platform in 'ABC':
        receipt(LOG/f'{unit}.{platform}.log',extra)
        for bits in (256,512):
            a,b=[LOG/f'{unit}.{platform}.{mode}.{bits}.tsv' for mode in ('release','san')]
            assert a.read_bytes()==b.read_bytes()
            for f in (a,b):
                d=table(f)
                assert len(d)==(94 if extra else 264)
                interval_checks(d,extra)
                rational_checks(d,extra)
                for k,v in d.items(): hits.setdefault((unit,k),[]).append(v)
    if args.arb or args.all:
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp,'verify.cpp').write_bytes(EXTRA if extra else CORE)
            data=json.loads(subprocess.check_output([sys.executable,'-B',str((SRC/'balls.py').resolve()),unit],cwd=tmp))
            for mode,txt in data.items():
                tmpfile=Path(tmp,'fresh.tsv')
                tmpfile.write_text(txt)
                fresh=table(tmpfile)
                assert set(fresh)==set(d)
                interval_checks(fresh,extra)
                rational_checks(fresh,extra)
                for k,(lo,hi) in fresh.items():
                    assert lo<=points[unit,k]<=hi
                print(unit,mode,'byte matches', [p for p in 'ABC' if txt.encode()==(LOG/f'{unit}.{p}.{mode}.tsv').read_bytes()])
assert set(points)==set(hits)
common=[{},{}]
for (u,k),values in hits.items():
    assert len(values)==12
    a=max(x for x,y in values)
    b=min(y for x,y in values)
    assert a<=points[u,k]<=b
    common[u=='horizon'][k]=(a,b)
challenges(*common)
print("24 tables, 4296 rows, 96 negative controls, 358 point inclusions")
en=(LOG/'enclose.log').read_text()
roots=(LOG/'roots.log').read_text()
assert 'PASS both roots' in roots and 'PASS K and sixth root' in en
assert len(re.findall(r'^S[12] coverage ',roots,re.M))==6
for k,l,h in re.findall(r'(U|K) \[([\d.]+),([\d.]+)\]',en):
    if k=='K':k='Kmin'
    assert Q(l)<=points['verify',k]<=Q(h)
for i,reported in enumerate([('1.901125298527051','13.22562059','531.58345707','-1.75733296'),
                             ('1.901707344086331','13.02946296','531.55281941','-1.73211281')],1):
    for label,key,z in zip(['rho','entropy','Weyl','mass'],['rho','S_unit','dS_dw_unit','m2'],reported):
        x=re.search(r'^S'+str(i)+' '+label+r' \[([^,]+),([^\]]+)\]',roots,re.M)
        a,b=map(Q,x.groups())
        radius=Q(1,2*10**len(z.split('.')[1]))
        assert Q(z)-radius<a<=points['horizon',f'S{i}.{key}']<=b<Q(z)+radius
        if label=='rho':assert b-a<Q('2.36e-24')
        assert all(a<=lo<=hi<=b for lo,hi in hits['horizon',f'S{i}.{key}'])
        print('independent enclosure S'+str(i),key,'rounds to',z,'width',float(b-a))
print('PASS independent certificates')

