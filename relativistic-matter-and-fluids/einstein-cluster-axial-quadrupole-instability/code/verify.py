"""Offline checks for the supplied archive. Computational replay commands are in README.md."""
from fractions import Fraction as Q
import hashlib, json, os, re, subprocess as sp, sys
from pathlib import Path
import numpy as np
from flint import ctx,arb,acb
if not __debug__: raise RuntimeError("Enable assertions")
sys.argv[1:]=[str(Path(x).resolve()) for x in sys.argv[1:]]
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
E=ROOT/'evidence'
def seal():
    index=Path('SHA256SUMS')
    files={p.as_posix() for p in Path('.').rglob('*') if p.is_file() and p!=index}
    rows=[row.split('  ',1) for row in index.read_text().splitlines()]
    assert len(rows)==len(files) and set(k for _,k in rows)==files
    for digest,k in rows:
        assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==digest,k
    print(len(files),'hashes PASS')
def formal():
    os.chdir(ROOT/'formal')
    sys.path.insert(0,str(Path.cwd()))
    import replay
    log=(E/'lean.txt').read_text()
    assert log.startswith('58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf\nLean (version 4.37.1,')
    names=[]
    for i,k in enumerate(replay.modules):
        s=Path(k+'.lean').read_text()
        assert 'compiled '+k+' '+replay.digest(s) in log
        ns=re.search('^namespace (\\w+)',s,re.M)[1]
        names.extend(ns+'.'+t for t in re.findall(r'^theorem (\S+)',s,re.M))
        if i==3:assert len(names)==41
    assert len(set(names))==len(names)==86
    for q in names:
        m=re.search("'"+re.escape(q)+r"' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",log)
        assert m and (not m[1] or set(m[1].split(', '))<={'Classical.choice','propext','Quot.sound'}),q
    tests=json.loads(Path('tests.json').read_text())
    assert len(tests)==78
    for i,t in enumerate(tests):
        s,a,b=replay.trial(i,t)
        pat='reject %d %s %s '%(i,t[0],replay.digest(s))
        row=re.search('^'+pat+r'Fault\.lean:(\d+):\d+: error',log,re.M)
        assert row and a<=int(row[1])<=b
    print('Lean record PASS for 11 modules, 86 queries and 78 rejection locations')
    os.chdir(ROOT)
def verify_counts(text):
    assert text.count("shell steps=2498 order=65")==2
    assert text.count("exterior steps=163 order=144")==2
    assert text.count("shift=0 arcs=12 positive=1 negative=0 winding=1")==6
    assert text.count("shift=3 arcs=12 positive=1 negative=1 winding=0")==6
    bounds=re.findall(r"^log norm <= \[([^ ]+) \+/- ([^]]+)\]$",text,re.M)
    assert len(bounds)==2 and all(Q(a)+Q(b)<11 and Q(b)>0 for a,b in bounds)
    rows=re.findall(r"^det \[([^ ]+) \+/- ([^]]+)\] \+ \[([^ ]+) \+/- ([^]]+)\]\*I$",text,re.M)
    (a,ar,b,br),(c,cr,d,dr)=[tuple(map(Q,z)) for z in rows]
    assert min(ar,br,cr,dr)>0
    assert (abs(a)+ar)**2+(abs(b)+br)**2<Q("1e-76")
    delta=Q("1e-28")
    assert -49000<(d-dr-b-br)/delta<(d+dr-b+br)/delta<-46000
    def E(t):
        R=Q("1e-6")
        assert 0<t<R
        return 5000000*(t/R)**2/(1-t/R)
    for n in (16,20,25,32,38,42):
        s=Q(1,10**n)
        for shift in (0,3):
            t=(2+shift)*s
            assert Q("1e-38")+E(t)+t*E(delta)/delta<46000*s*max(1,shift-1)
    print("Rational disk residual, secant, and 12 Rouché inequalities PASS")
def winding():
    ctx.prec=640
    log=(E/'winding.txt').read_text()
    assert log.startswith('precision 640') and log.count('vacuum steps 219')==2
    q=[arb(v) for v in re.findall(r'shell steps 5285 sup log amplification (\[.*?\])',log)]
    assert len(q)==2 and all(u<11 for u in q)
    a,b=[acb(arb(x),arb(y)) for x,y in re.findall(r'^determinant (\[.*?\]) \+ (\[.*?\])j$',log,re.M)]
    h=arb('1e-26')
    slope=(b-a)/h
    assert abs(a)<arb('1e-38') and abs(slope)>46000
    print('Re-evaluated determinant from printed enclosures',a.str(12),'secant',slope.str(14))
    # Loosely enlarge both majorants and compare to the entire boundary
    R=arb('1e-6')
    assert arb('.0035')**2*6*10**6*arb(11).exp()<5000000
    def loss(t):return 5000000*(t/R)**2/(1-t/R)
    for n in (16,20,22,25,32,38,42):
        r=arb(10)**(-n)
        for m in (0,3,-4):
            t=(2+abs(m))*r
            ratio=(abs(a)+loss(t)+t*loss(h)/h)/(abs(slope)*r*max(abs(m)-1,1))
            assert t<R and ratio<1
            assert re.search(rf'^square 1e-{n} shift {re.escape(format(m,"+d"))} .* winding {int(m==0)}$',log,re.M)
            print('square',n,'shift',m,'inflated error ratio',ratio.str(6),'winding',int(m==0))
def records():
    for key in ('flux','shear','edge_flux','shot'):
        a,b=[(E/'paired'/(key+'_'+kind+'.txt')).read_bytes() for kind in ('release','san')]
        assert a==b and b'Arb bits 640' in a and a.endswith(b' PASS\n')
    for key,req in [('cone','46895'),('shear','87243'),('flux','789586'),('edge_flux','12288'),('shot','winding PASS')]:
        s=(E/(key+'.txt')).read_text()
        assert req in s and 'Arb bits 640' in s and 'PASS' in s
    verify_counts((E/'shot.txt').read_text())
    verify_counts((E/'paired/shot_release.txt').read_text())
    verify_counts((E/'ball-replay.txt').read_text())
    winding()
    results=(E/'reintegration.txt').read_text()
    diffs=np.array([list(map(float,line.split()[2:])) for line in results.splitlines() if line.startswith('relative differences')])
    assert results.endswith('PASS\n') and diffs.shape==(31,4) and np.max(diffs)<1.e-5
    print('Recorded trajectory differences, maximum',np.max(diffs))
    def rows(name,tag):
        return [list(map(float,s.split()[1:])) for s in (E/(name+'.txt')).read_text().splitlines() if s.split()[0]==tag]
    z=np.array(rows('refine','roots'))
    spline=np.ravel(rows('spline-run-48','root'))[::-1]
    assert z.shape==(5,5) and (np.diff(z,axis=1)<0).all() and (z>.0004).all()
    assert abs(z[-1,0]-.0028922)<5e-8 and np.max(abs(z[-1]-spline))<4e-10
    assert list(map(len,rows('controls','roots')))==[5,3,1,0,0,5,5]
    assert list(map(len,rows('widths','roots')))==[1,1,4,4]
    x,y,phase,logabs=np.loadtxt('orbits/contour.csv',delimiter=',').T
    assert len(x)==989 and np.isfinite(logabs).all()
    assert np.all((x==.0004)|(x==.006)|(y==.012)) and y.min()==0 and y.max()==.012
    steps=np.diff(np.unwrap(phase))
    assert np.max(abs(steps))<.15 and abs(steps.sum()/np.pi-5)<1e-6
    v=np.loadtxt('orbits/profiles.csv',delimiter=',')
    assert v.shape==(1001,6) and np.allclose(abs(v[:,1:]).max(axis=0),1)
    print('Warm grids, profiles, controls and sampled phase PASS')
def replay_python():
    for folder,scripts in [('cold','edge maximum identities residues ricci check'),('orbits','fit compare'),('transport','check'),('notes/selected','budget persistence')]:
        for script in scripts.split():
            out=sp.check_output([sys.executable,'-B',script+'.py'],cwd=folder,text=True)
            if script=='ricci':
                assert 't-phi residual : 0' in out and 'x-phi residual : 0' in out and ' /  0' in out
            if script=='fit':
                assert '0.0028902' in out and '0.0028916' in out and '18.4340' in out
            if folder=='notes/selected':
                assert out==(Path(folder)/(script+'.txt')).read_text()
            if folder=='transport':
                assert 'WARNING time-step spread on coarse hot shear' in out
                print('Known exception retained, coarse shear spread exceeds 1e-5')
            print(folder,script,'PASS',flush=True)
if __name__=='__main__':
    seal()
    formal()
    records()
    replay_python()
    if len(sys.argv)>1:
        sp.run([sys.executable,'-B','numbers/check.py',sys.argv[1]],check=True)
    if len(sys.argv)>2:
        sp.run([sys.executable,'-B','numbers/source.py',sys.argv[1],sys.argv[2]],check=True)
    print('PASS')
