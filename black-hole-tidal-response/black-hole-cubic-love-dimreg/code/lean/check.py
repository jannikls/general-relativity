from pathlib import Path
import subprocess as sp, hashlib,re,json,sys
assert __debug__ and Path.cwd()==Path(__file__).resolve().parent
def run(*a, reject=False):
    p=sp.run(['lean','-j2',*a],text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
    if p.returncode!=int(reject):raise RuntimeError((a,p.returncode,p.stdout[:2400]))
    return p.stdout
ver=run('--version').strip()
assert 'version 4.37.1,' in ver
mods='Prelude Scheme Families Toda Rows'.split()
src={m:Path(m+'.lean').read_text() for m in mods}
for m in mods:
    assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b',src[m])
    Path(m+'.olean').unlink(missing_ok=True)
for m in mods:
    print('compiling',m,flush=True,file=sys.stderr)
    out=run('-o',m+'.olean',m+'.lean')
    assert not out,out[:1000]
buf=['import Families','import Rows','import Toda','namespace Love','open Polynomial','noncomputable section','set_option maxHeartbeats 12000000','set_option maxRecDepth 8192','variable {A : Type} [Ring A]']
ranges={}
for m,s in src.items():
    for r in re.finditer(r'^theorem (\w+)\b.*?(?=\n(?:theorem |def |end|--|structure |open |abbrev |variable |macro )|\Z)',s,re.S|re.M):
        n=r[1];st=r[0].strip()
        assert n not in ranges
        st,proof=st.split(' := by',1)
        if n=='upper_modes':
            st=st.replace('jet₃ a k t u =','jet₃ a k t u + 1 =')
        else:
            a,b=st.replace(" =\n"," = ").rsplit(' = ',1)
            st=a+' + 1 = '+b
        st=st+' := by'+proof
        lo=len(buf)+1
        buf.extend(st.replace('theorem '+n,'theorem fault_'+n,1).splitlines())
        ranges[n]=(lo,len(buf))
buf+=['end','end Love']
Path('Audit.lean').write_text('import Families\nimport Rows\nimport Toda\n'+''.join('#print axioms Love.'+n+'\n' for n in ranges))
audit={}
for line in run('Audit.lean').splitlines():
    p=re.fullmatch(r"'Love\.(\w+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)",line)
    assert p and p[1] not in audit,line
    audit[p[1]]=p[2].split(', ') if p[2] else []
    assert set(audit[p[1]])<={'propext','Quot.sound','Classical.choice'}
assert set(audit)==set(ranges)
Path('Negative.lean').write_text('\n'.join(buf)+'\n')
print('mutating',len(audit),file=sys.stderr,flush=True)
diag=run('-DmaxErrors=2000','Negative.lean',reject=True)
Path('diagnostics.log').write_text(diag)
problems={}
for ln,reason in re.findall(r'^Negative.lean:(\d+):\d+: error: (.*)',diag,re.M):
    n,=[n for n,(a,b) in ranges.items() if a<=int(ln)<=b]
    problems.setdefault(n,[]).append(reason)
    assert not re.search('unknown|unexpected|parser|timeout|heartbeat|invalid|import|failed to synthesize|ambiguous',reason,re.I),(n,reason)
assert set(problems)==set(audit),set(audit)-set(problems)
print(json.dumps(dict(version=ver,accepted=audit,mutants=problems,
    digests={k:hashlib.sha256(v.encode()).hexdigest() for k,v in src.items()},
    faults_sha256=hashlib.sha256(Path('Negative.lean').read_bytes()).hexdigest()),indent=1))
