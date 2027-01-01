"""Verify the bundled evidence offline."""
from pathlib import Path
import subprocess,sys,re,hashlib,json
from fractions import Fraction as F
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
sys.dont_write_bytecode=True
# Trusted release pin for all payload lines except this verifier's own line.
# Authenticate verify.py or SHA256SUMS independently before running package code.
PAYLOAD = 'ebbced403bf7eb3b74aa332bc94d28e3e8b18677fa7f397ce27769862d53c364'
def sha(data):return hashlib.sha256(data).hexdigest()
def integrity():
    entries = sorted(Path('.').rglob('*'))
    dirs = {'src','evidence','evidence/lean','evidence/independent','evidence/three_hosts'}
    lines = {}
    for p in entries:
        if p.is_symlink() or not (p.is_file() or (p.is_dir() and str(p) in dirs)):
            raise SystemExit(f'Unexpected entry {p}')
        if p.is_file() and str(p) != 'SHA256SUMS':
            lines[str(p)] = f'{sha(p.read_bytes())}  {p}\n'.encode()
    if b''.join(lines.values()) != Path('SHA256SUMS').read_bytes():
        raise SystemExit('Manifest mismatch')
    del lines['verify.py']
    if sha(b''.join(lines.values())) != PAYLOAD:
        raise SystemExit('Payload differs from the public release')
def parse(s):
    num=r'-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?'
    assert re.fullmatch(rf'{num}|\[{num} \+/- {num}\]',s),s
    v=s.strip('[]').split(' +/- ')
    mid=F(v[0]);rad=F(v[1]) if len(v)>1 else F(0)
    assert 0<=rad
    return mid-rad,mid+rad
def certify(root):
    groups=[]
    for h in ('sample1','sample2','sample3'):
        log=(root/'three_hosts'/(h+'.log')).read_text()
        assert '6ee56d36436a0a00e0a257ec8c15c75a7369bdc94477f8a905982ac639c119a4  original C++ source' in log
        assert log.endswith('CLEAN\n')
        if h!='sample1':assert 0<int(re.search('max_rss_kb (\\d+)',log)[1])<1953125
        assert re.findall(r'^(?:BEGIN|END) .*$',log,re.M)==['BEGIN 256','END 256','BEGIN 512','END 512']
        for p in (256,512):
            raw=log.split(f'BEGIN {p}\n')[1].split(f'END {p}\n')[0]
            m={k:parse(v) for k,v in (l.split(' ',1) for l in raw.splitlines())}
            assert len(m)==len(raw.splitlines())==221
            assert m['speed.upper_integral_at_430'][1]<F(1,4)<m['speed.lower_integral_at_423'][0]
            assert m['slow'][1]<F('0.80268225') and m['sudden'][1]<F('0.46448336')
            assert m['witness.bits_lower'][0]>18202435036051
            for label,charge,tenth in [('Reference.',5280126243985,1428104817085),
                                       ('PDG.',5282642885771,1428785450121)]:
                for key,base in [('Qstar',charge),('Q_k0.1',tenth)]:
                    lo,hi=m[label+key]
                    assert base<lo<=hi<base+1
                lo,hi=m[label+'d_over_piell']
                assert F('6.444e-6')<lo<=hi<F('6.447e-6')
            lo,hi=m['box.Qstar']
            assert F('5.28e12')-F('8.92e9')<=lo<=hi<=F('5.28e12')+F('8.92e9')
            for k in ('','PDG.','box.'):
                r0,r1=('3.654e-22','3.739e-22') if k=='box.' else ('3.6756e-22','3.7243e-22')
                assert F(r0)<m[k+'ramp.r_lower_m'][0]<m[k+'ramp.r_upper_m'][1]<F(r1)
                assert m[k+'ramp.lower_margin'][0]>0
                assert max(m[k+'ramp.upper'+str(j)][1] for j in range(5))<m[k+'ramp.Khi'][0]
                assert m[k+'load.B'][1]<F('.06')
                assert m[k+'load.bits_upper'][1]<F('8.916e12' if k=='box.' else '8.8944e12')
                assert m[k+'unloaded.bits_upper'][1]<F('2.80e13')
                assert m[k+'witness.ceff_lower'][0]>F('.498') and m[k+'witness.empty_margin'][0]>0
            for key,(a,b) in m.items():
                if not key.startswith('box.'):assert b-a<max(abs(a),abs(b))*F(1,10**(46 if p==256 else 110)),key
            groups.append(m)
    for k in groups[0]:
        assert max(g[k][0] for g in groups)<=min(g[k][1] for g in groups),k
    assert all(g.keys()==groups[0].keys() for g in groups)
    log=(root/'lean/lean.log').read_text()
    assert 'version 4.37.1,' in log and log.endswith('ACCEPT 30 REJECTED 30\nCLEAN\n')
    assert 'a997e838500c6866a064a1b8e02d235ffa1922a0e02f4b1da96a5e8e49a4b1e9  Upstream.lean' in log
    for name in ['Upstream.lean','Extension.lean','mutate.py']:assert sha(Path('src',name).read_bytes())+'  '+name in log
    a,b=log.split('mutant SHA256')
    assert all(t not in a for t in ['sorry','error:','warning:'])
    names=re.findall(r"'\w+\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]",a)
    mutants=re.findall('^REJECT (\\w+) (\\d+) (\\d+) ',b,re.M)
    assert len(names)==len(set(names))==a.count('depends on axioms')==30
    assert [t[0] for t in mutants]==names
    assert all(int(x[2])<int(y[1]) for x,y in zip(mutants,mutants[1:]))
    errors=list(map(int,re.findall('Broken.lean:(\\d+):\\d+: error',b)))
    for _,l,h in mutants:assert any(int(l)<=i<=int(h) for i in errors)
    print(f'{len(m)} common intervals in six runs, 30 accepted proofs, 30 rejected mutations')
    return groups
def independent():
    folder=Path("evidence/independent")
    data=[]
    for h in ('a','b'):
        raw=(folder/(h+'.log')).read_text()
        assert re.findall('^prec .*$',raw,re.M)==['prec 256','prec 512']
        for block in raw.split('\nprec ')[1:]:
            assert 'success rss KiB' in block
            balls=[parse(x) for x in re.findall(r'\[-?\d[^]]*\]',block)]
            assert len(balls)==196
            data.append(balls)
    for row in zip(*data):
        assert max(a for a,b in row)<=min(b for a,b in row)
    assert 'all rows 600\n' in (folder/'geometry.log').read_text()
    assert len(json.loads(Path('evidence/related.json').read_text())['rows'])==19
    assert sha(Path("src/cert.cpp").read_bytes())=='32e6d086df3868c915a9034cc57b230c71a5209bbc7ffc0cf94c232f4465edea'
    replay=(folder/'control.log').read_text()
    for name in ['sample2','sample3']:
        log=Path('evidence/three_hosts',name+'.log').read_text()
        assert replay==log[log.index("FLINT "):log.index("max_rss_kb ")]
    print('196 independent interval intersections in four runs, public C++ replay matches both Linux archives')

def run():
    if sys.argv[1:]:
        raise SystemExit('Usage: python3 -B verify.py')
    integrity()
    assert subprocess.check_output([sys.executable,'-B','src/exact.py'])==Path('evidence/exact.txt').read_bytes()
    d=json.loads(Path('evidence/search.json').read_text())
    assert all(r['status']==200 for r in d)
    assert len({a[0] for r in d[3:10] for a in r['rows']})==410
    assert len({a[1] for r in d[3:10] for a in r['rows'] if a[1]})==341
    assert [r['total'] for r in json.loads(Path('evidence/more.json').read_bytes())]==[27,8,0,6,9]
    g=certify(Path('evidence'))
    fresh=subprocess.check_output([sys.executable,'-B','negative.py'],cwd='src')
    assert sha(fresh)=='40ba8bb02250a7ce14b144264f3d5c41c5f91f177099c729a718a08197c62e1e'
    # The second set has an independent digest and a published line summary.
    # Check its correspondence with proof spans, without invoking a compiler.
    span_text=fresh.decode()
    items=list(re.finditer(r'^theorem (\w+).*?:= by',span_text,re.S|re.M))
    starts=[span_text.count('\n',0,m.start())+1 for m in items]+[len(span_text.splitlines())+1]
    recorded=Path('SCOPE.md').read_text().split('first diagnostic lines in theorem order were ')[1].split('.')[0]
    positions=list(map(int,re.findall(r'\d+',recorded)))
    assert len(items)==len(positions)==30
    assert [m[1] for m in items]==re.findall(r'^REJECT (\w+)',Path('evidence/lean/lean.log').read_text(),re.M)
    assert all(lo<=x<hi for lo,x,hi in zip(starts,positions,starts[1:]))
    print('Independent negative source and all 30 recorded diagnostic positions match')
    independent()
    integrity()
    print('PASS. Intact manifest, exact algebra and saved numerical checks.')
if __name__=='__main__':run()
