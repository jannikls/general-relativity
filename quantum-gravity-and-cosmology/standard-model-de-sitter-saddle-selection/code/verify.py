"""Verify the complete release, Lean diagnostic headers and exact ball intersections."""
import hashlib, pathlib, re, subprocess, sys
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run without -O")
sys.dont_write_bytecode=True
here=pathlib.Path(__file__).resolve().parent
src=here/'src'
ev=here/'evidence'
sys.path.insert(0,str(src))
from mutants import tests
def sha(data):
    return hashlib.sha256(data).hexdigest()
def manifest():
    m=here/'SHA256SUMS'
    rows=m.read_text().splitlines()
    assert all(re.fullmatch(r'[0-9a-f]{64}  \S+',r) for r in rows)
    files=list(here.rglob('*'))
    assert not any(f.is_symlink() for f in files)
    actual={f.relative_to(here).as_posix():sha(f.read_bytes()) for f in files if f.is_file() and f!=m}
    assert len(rows)==len(actual) and actual=={r[66:]:r[:64] for r in rows}
    print(len(rows),'sealed files verified',flush=True)
def lean(log):
    source=(src/'Cert.lean').read_text()
    assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide|sorryAx)\b',source)
    base,mut=log.split('LEAN_OK\n')
    assert 'Lean (version 4.37.1,' in base and '58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf' in base
    assert sha(source.encode())+'  Cert.lean\n' in base
    assert all(t not in base for t in ['error','warning:','sorryAx'])
    axs=re.findall(r"^'Saddle\.(\w+)' depends on axioms: \[(.*?)\]$",base,re.M)
    assert [a for a,_ in axs]==re.findall(r'^theorem (\w+)',source,re.M)
    assert len(axs)==30 and all(set(v.split(', '))<={'Classical.choice','Quot.sound','propext'} for _,v in axs)
    blocks=mut.split('rejected\n')
    assert blocks.pop()=='' and len(blocks)==len(tests)==27
    assert not re.search('unknown identifier|unexpected token|panic|interrupted|timeout|heartbeat|out of memory',mut,re.I)
    for i,((before,after),block) in enumerate(zip(tests,blocks)):
        assert source.count(before)==1
        name=f'Case{i:02}.lean'
        digest=sha(source.replace(before,after).encode())
        assert block.startswith(digest+'  '+name+'\n')
        assert re.search('^'+re.escape(name)+r':\d+:\d+: error:',block,re.M)
    print('30 theorems, standard axioms only, 27 file-specific rejections')
def interval(v):
    if v.startswith('['):
        assert v.endswith(']')
        c,r=map(Q,v[1:-1].split(' +/- '))
    else:
        c,r=Q(v),Q(0)
    assert 0<=r<Q(1,10**48)
    return c-r,c+r
def matrix(data,capped):
    assert sha((src/'cert.cpp').read_bytes())+'  cert.cpp\n' in data
    assert '-fsanitize=address,undefined' in data and '-O3 -DNDEBUG' in data
    assert not re.search('ERROR:|SUMMARY:|FAIL|runtime error|LeakSanitizer',data)
    if capped:
        for key,val in [('memory.max','2147483648'),('memory.swap.max','0')]:
            assert re.findall('^'+re.escape(key)+r' (.*)$',data,re.M)==[val]
        peak,=re.findall(r'^memory\.peak (.*)$',data,re.M)
        assert peak.isdecimal() and 0<int(peak)<2147483648
    groups=re.findall(r'^start (\w+) (\d+)\n(.*?)^pass \1 \2$',data,re.S|re.M)
    assert [(a,b) for a,b,_ in groups]==[(m,b) for m in ['Release','Sanitized'] for b in ['256','512']]
    assert data.count('\nstart ')==data.count('\npass ')==4
    for _,bits,body in groups:
        assert 'bits '+bits+'\n' in body
        entries=re.findall(r'^ball (\S+) (.+)$',body,re.M)
        row={k:interval(v) for k,v in entries}
        assert len(row)==len(entries)==62
        yield row
def combine(rows):
    assert all(row.keys()==rows[0].keys() for row in rows)
    joint={}
    for k in sorted(rows[0]):
        lo=max(r[k][0] for r in rows)
        hi=min(r[k][1] for r in rows)
        assert lo<=hi,k
        joint[k]=lo,hi
    targets=dict(ProductPhys='11.164540697019006111293570076028272',
                 VW_A51='-18.208081215375730953129104108478169',
                 Dprime='-0.309480686250032074399687994380365',
                 nu='0.281701557908774005923342651117',
                 Page_BL='7.85683171917890684827145764412',
                 flux1_1='0.409962855293619487525547423635',
                 foldX51='1.70441019634797094')
    targets['flux1_-1']='1.50464918248822955389270045211'
    for k,s in targets.items():
        u=Q(1,2*10**len(s.split('.')[1]))
        assert all(Q(s)-u<r[k][0]<=r[k][1]<Q(s)+u for r in rows),k
    for k,v in dict(D0='581/45',S4_SMformal='135/8',S4_BL='779/45',Product_SMformal='319/36',
            Product_BL='139/15',CP2_BL='1457/120',CP2_SMformal='47/4',pureIndex1=12,
            pureIndex3=156,plusCross='75/16',threeCross='25/13',threshold_over_alpha7='1/49').items():
        assert joint[k][0]<=Q(v)<=joint[k][1],k
    return joint
def compare(joint):
    values=dict(re.findall(r'^value (\S+) (\S+)$',(ev/'check_values.log').read_text(),re.M))
    assert len(values)==56
    cut=Q(values['epsCLW'])
    values['epsCLW']=(1-2*cut)/(1-cut)
    for k,s in values.items():
        assert joint[k][0]<=Q(s)<=joint[k][1],k
    shell=re.findall(r'^(D0|Dprime|VW_A51|ProductPhys) (\S+)$',(ev/'check_spectrum.log').read_text(),re.M)
    assert len(shell)==8 and len(dict(shell))==4
    for k,s in shell:
        lo,hi=joint[k]
        assert max(lo-Q(s),Q(s)-hi)<Q(1,10**55)
    for k,p in [('MellinSmallError',72),('MellinTailError',80)]:
        lo,hi=joint[k]
        assert 0<lo<=hi<Q(1,10**p)
def archived():
    lean((ev/'lean.log').read_text())
    rows=[row for i in range(1,12) for row in matrix((ev/f'num{i:02}.log').read_text(),i in [2,5,8])]
    assert len(rows)==44
    joint=combine(rows)
    compare(joint)
    print('44 runs, 62 common intersections, 56 independent values, two shell sums')
    return joint
def table(joint):
    return 'quantity\tlower\tupper\n'+''.join(f'{k}\t{a}\t{b}\n' for k,(a,b) in joint.items())
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--symbolic'],['--live'])
    manifest()
    joint=archived()
    subprocess.run([sys.executable,"-B",str(src/"quantities.py")],check=True)
    assert table(joint)==(ev/'intervals.tsv').read_text()
    if '--symbolic' in sys.argv:
        subprocess.run([sys.executable,"-B",str(src/"coefficients.py")],check=True)
        for name in ['exact','check_fields','check_geometry','check_values','check_spectrum']:
            log=subprocess.check_output([sys.executable,'-B',str(src/(name+'.py'))])
            assert log==(ev/(name+'.log')).read_bytes(),name
            print(name,'recomputed')
    if '--live' in sys.argv:
        from remote import live
        ll,ar=live()
        lean(ll)
        combine([joint,*matrix(ar,True)])
        print('Fresh build intersects the entire archive')
        manifest()
