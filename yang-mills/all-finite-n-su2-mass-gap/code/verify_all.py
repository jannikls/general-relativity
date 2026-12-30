#!/usr/bin/env python3
"""Check the singlet-gap certificates in an isolated, unpacked copy."""
from pathlib import Path
import argparse, ast, hashlib, json, os, re, subprocess as sp, sys
if not __debug__:
    raise SystemExit('Run without -O or PYTHONOPTIMIZE')
sys.dont_write_bytecode=True
os.environ['PYTHONDONTWRITEBYTECODE']='1'
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
sys.path[:0]=[str(ROOT/p) for p in ('cert','lean','checks')]
import hosts, probe, compare, tempfile, shutil, shlex
import check as lean

def digest(data):
    return hashlib.sha256(data).hexdigest()

def manifest(base):
    records={}
    for l in (base/'SHA256SUMS').read_text().splitlines():
        h,p=l.split('  ',1)
        assert not Path(p).is_absolute() and '..' not in Path(p).parts and p not in records
        assert h==digest((base/p).read_bytes()),p
        records[p]=h
    return records

def seal():
    m=manifest(ROOT)
    actual={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()}
    actual.discard('SHA256SUMS')
    assert set(m)==actual,actual.symmetric_difference(m)
    assert not (ROOT/'.lake').exists()
    assert not any(p.is_symlink() for p in ROOT.rglob('*'))
    print('Local seal verified',len(m),'files',flush=True)

def papers():
    for url,record in json.loads(Path('evidence/sources.json').read_text()).items():
        b=sp.check_output(['curl','-fsSL','--retry','2','--max-time','60',url])
        assert record=={'bytes':len(b),'sha256':digest(b)},url
        print('Matched',url,flush=True)

def number(s,d):
    assert re.fullmatch(r'\d+\.\d{'+str(d)+r'}',s)
    return int(s.replace('.',''))

def tables(tex,src,rows,log,controls=None):
    if controls is None:controls=Path('BREAKER.md').read_text()
    assert len(rows)==len(log)==59
    for j,key in enumerate(('shiftRow','gainRow','roomRow'),2):
        data=ast.literal_eval(re.search('def '+key+r' : List ℕ := (\[.*\])',src)[1])
        assert data==[0,0]+[r[j] for r in rows]
    assert r'\frac{E_1-E_0}{F}\ge\kappa_N\ge\frac{11}{10}' in tex
    assert r'11/10 &N\ge61.' in tex
    def lines(cols):
        return [s[:-2].split('&') for s in tex.splitlines()
                if re.match(r'^\d',s) and s.endswith(r'\\') and s.count('&')==cols-1]
    assert [s.strip() for s in tex.split(r'\kappa_N=')[1].split(r'\begin{cases}')[1].split(r'\end{cases}')[0].strip().splitlines()]==[
        r'1.139 &N=2,\\',r'1.100 &3\le N\le28,\\',r'1.112 &29\le N\le39,\\',
        r'1.121 &40\le N\le60,\\',r'11/10 &N\ge61.']
    ledger={}
    for values in lines(9):
        for group in (values[:5],values[5:]):
            for j,u in enumerate(group[1:]):
                if u!='---':
                    key=(int(group[0]),j)
                    assert key not in ledger
                    ledger[key]=int(u)
    original=[list(map(int,l.split())) for l in Path('cert/trials').read_text().splitlines()[:205]]
    assert len(ledger)==205 and all(ledger[m,j]==u for m,j,u in original)
    assert '1.2441455' in tex and '1.2441503' in tex
    assert r'\frac{983}{2000000}' in tex
    assert r'\frac{377058622658823}{40960000000000000}' in tex
    assert r'\frac{218695199635898059}{25920000000000000000}' in tex
    assert r'1.050+.071=1.121' in tex and r'1.034+.066=1.100' in tex
    expanded=[]
    for group,*vals,ratio in lines(10):
        first,*last=map(int,group.split('--'))
        assert len(last)<2
        for n in range(first,(last or [first])[0]+1):
            v=list(map(int,vals))
            assert v[1]+v[2]==number(ratio,3)
            expanded.append([n]+v)
    assert expanded==[r[:9] for r in rows]
    assert min(r[2]+r[3] for r in rows)==1100
    # Pin the separate upper tests, not just their sums.
    temple=[(1394,11050),(1079,13990),(964,15397),(900,16218),(861,16758),
            (835,17139),(824,17435),(809,17651),(797,17823)]
    for i,(r,l) in enumerate(zip(rows,log),2):
        assert i==r[0]==int(l[1])
        assert int(l[2])==r[2]+r[3]
        assert tuple(r[-2:])==tuple(map(int,l[-2:]))==(temple[i-2] if i<=10 else (0,0))
    checks=re.findall(r'^\| (\d+) \| (\d+\.\d+) \| (\d+) \| (\d+) \| (\d+\.\d+) \|$',controls,re.M)
    assert len(checks)==9
    for i,(idx,k,a,b,z) in enumerate(checks):
        assert int(idx)==i+2 and number(k,3)==int(log[i][2])
        assert (int(a),int(b))==temple[i] and number(z,4)==int(a)+int(b)
    comp=lines(5)
    assert len(comp)==10
    for n,(idx,k,upper,lower,prior) in enumerate(comp,2):
        # Pin the quoted unscaled arivero column to the reviewed revision.
        assert prior==['.39','.23','.18','$+$','$+$','$+$','$+$','.013','.031','.003'][n-2]
        row=rows[n-2]
        assert int(idx)==n
        x=number(k,3)
        assert x==row[2]+row[3]
        y=number(lower,4)
        assert y**3<=(n-1)*(10*x)**3<(y+1)**3
        assert (number(upper,4)==sum(temple[n-2]) if n<=10 else upper=='---')
    short=lines(6)
    assert len(short)==6
    for n,(idx,*fields,needed) in enumerate(short,2):
        assert n==int(idx)
        assert number(needed,3)==rows[n-2][2]+rows[n-2][4]
        for j,k in enumerate(fields,3):
            v=log[n-2][j]
            if v=='-':assert n==2 and j==6 and k=='---'
            else:
                q=number(k,5)
                assert q*10**5<=int(v)-1 and int(v)+1<=(q+1)*10**5

def stitching():
    rows=[list(map(int,l.split())) for l in Path('cert/trials').read_text().splitlines()[206:]]
    tex=Path('manuscript.tex').read_text()
    assert Path('manuscript.pdf').read_bytes().startswith(b'%PDF')
    src=Path('lean/Gap.lean').read_text()
    log=[l.split() for l in Path('evidence/gap.log').read_text().splitlines()[206:-1]]
    tables(tex,src,rows,log)
    # In-memory negative controls. These bypass all digests.
    def reject(*args):
        try:tables(*args)
        except AssertionError:return
        raise AssertionError('semantic mutation survived')
    for a,b in [('1.5864','1.5865'),('11&1.100','11&1.101'),('&1.2444&','&1.2445&'),
                ('2.97729','2.97730'),('11/10 &N','12/10 &N'),('29--39','29--38'),
                ('2.2000&.013','2.2000&.130')]:
        assert tex.count(a)==1,a
        reject(tex.replace(a,b),src,rows,log)
    reject(tex,src,rows,log,Path('BREAKER.md').read_text().replace('| 1394 |','| 1395 |'))
    bad=[r[:] for r in log]
    bad[0][-2:]=['1395','11049']
    reject(tex,src,rows,bad)
    reject(tex,src.replace('[0, 0, 1000, 993','[0, 0, 1000, 994'),rows,log)
    print('Comparison tables and 10 semantic mutation checks passed',flush=True)


def receipts():
    def read(name):return json.loads(Path('evidence',name+'.json').read_text())
    lean.validate(read('lean'))
    probe.validate(read('scope'))
    edits={(k.split('_')[0],a,b) for k,(_,__,a,b,h) in lean.generate()[1].items()}
    edits.update((k,*v) for k,v in probe.edits.items())
    assert len(edits)==68
    common=compare.numeric(read('independent'),read('runs'))
    tex=Path('manuscript.tex').read_text()
    margin=tex.split(r'\eqref{margin} by $512000000000000$ gives respectively')[1].split(r'\end{align*}')[0]
    signed=[int(t) for t in re.findall(r'[-+]?\d{9,}',margin)]
    expected=[int(i) for line in common[0].splitlines()[:2] for i in line.split('coefficients ')[1].split() if int(i)]
    assert signed==expected and len(expected)==13
    import slack
    assert slack.render()==Path('evidence/slack.csv').read_text()
    ledger=read('numbers')
    meta=ledger['summary']
    assert meta['pdf']==digest(Path('manuscript.pdf').read_bytes()) and meta['unmatched']==0
    assert meta['tokens']==len(ledger['records'])
    assert meta['digits']==sum(len(re.findall('[0-9]',t)) for page,t,loc in ledger['records'])
    print('All radial trials and finite slacks matched. Numeric ledger bound to PDF.',flush=True)
    return common

def replay_numeric(expected,compiled,sanitize):
    """Build and run sequentially. Every generated file stays in a private directory."""
    with tempfile.TemporaryDirectory() as w:
        tmp=Path(w)
        env=dict(os.environ,TMPDIR=w,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
                 VECLIB_MAXIMUM_THREADS='1',ASAN_OPTIONS='halt_on_error=1:quarantine_size_mb=16')
        def run(*cmd,inp=None):
            return sp.check_output(cmd,cwd=tmp,env=env,input=inp)
        for f,b in compare.inputs().items():(tmp/f).write_bytes(b)
        for f,t in zip(('axis','contacts','bounds','two'),expected[:4]):
            assert run(sys.executable,'-B',f+'.py').decode()==t,f
            print(f,'matched',flush=True)
        if not compiled:return
        shutil.copy('cert/gap.cpp',tmp)
        h='studio' if sys.platform=='darwin' else 'linux'
        for mode in (['release','san'] if sanitize else ['release']):
            for primary in [True,False]:
                cmd=hosts.command(h,mode) if primary else compare.commands(h)[4 if mode=='release' else 7]
                run(*shlex.split(cmd))
                for bits in ('256','512'):
                    if primary:
                        h1,h2,body=run('./run',bits,inp=(tmp/'trials').read_bytes()).split(b'\n',2)
                        assert h1==b'Arb '+bits.encode() and h2.startswith(b'FLINT 3.')
                        assert body==Path('evidence/gap.log').read_bytes()
                    else:
                        hdr,body=run('./check',bits).decode().split('\n',1)
                        assert hdr.startswith('3.') and hdr.endswith(' '+bits) and body==expected[4]
                    print('Power sums' if primary else 'Axis and disk',mode,bits,'matched',flush=True)

def mutations():
    """Reject three deliberately altered, freshly sealed copies without relying on digests."""
    with tempfile.TemporaryDirectory() as w:
        t=Path(w)/'test'
        shutil.copytree(ROOT,t)
        tex=(ROOT/'manuscript.tex').read_text()
        for a,b in [('2.2000&.013','2.2000&.130'),('15234323,439840089','15234324,439840089'),('27795,487426','27796,487426')]:
            assert tex.count(a)==1
            (t/'manuscript.tex').write_text(tex.replace(a,b))
            entries=[digest(p.read_bytes())+'  '+p.relative_to(t).as_posix()+'\n' for p in sorted(t.rglob('*')) if p.is_file() and p.name!='SHA256SUMS']
            (t/'SHA256SUMS').write_text(''.join(entries))
            target='import verify_all as v;v.seal();'+('v.stitching()' if a.startswith('2.') else 'import exact')
            x=sp.run([sys.executable,'-B','-c',target],cwd=t,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
            assert x.returncode!=0 and 'Local seal verified' in x.stdout and 'AssertionError' in x.stdout
            assert ('assert prior==' if a.startswith('2.') else 'check(int(scale)*m[j]-printed)') in x.stdout,x.stdout[-500:]
            print('Rejected re-sealed change',a,'to',b,flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipts-only',action='store_true',help='skip fresh mathematical computations')
    parser.add_argument('--compiled',action='store_true',help='also compile both C++ implementations')
    parser.add_argument('--sanitize',action='store_true',help='include instrumented and release C++ builds')
    parser.add_argument('--mutations',action='store_true',help='also test three deliberately changed sealed copies')
    parser.add_argument('--papers',action='store_true',help='refetch the five pinned literature objects with curl')
    args=parser.parse_args()
    if args.receipts_only and (args.compiled or args.sanitize or args.mutations):parser.error('conflicting options')
    seal()
    stitching()
    expected=receipts()
    if args.papers:papers()
    if not args.receipts_only:
        for p in ('radial','rational','exact','breaker'):
            sp.run([sys.executable,'-B',f'cert/{p}.py'],check=True)
        replay_numeric(expected,args.compiled or args.sanitize,args.sanitize)
        if args.mutations:mutations()
    seal()
    print('Singlet gap certificate checks passed')
if __name__=='__main__':main()
