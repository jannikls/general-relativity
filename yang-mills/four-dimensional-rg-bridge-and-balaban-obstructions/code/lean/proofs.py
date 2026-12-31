"""Fresh unmodified builds and one independent process per statement edit."""
from pathlib import Path
import ast, hashlib, subprocess as sp, re, json, os, sys, shlex
REV='58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf'
def sha(s): return hashlib.sha256(s.encode()).hexdigest()
def cases(source,edits):
    assert re.findall(r'^theorem (\w+)',source,re.M)==[n for n,_,_ in edits]
    assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial|implemented_by)\b',source)
    for name,x,y in edits:
        b=source.index('theorem '+name+' ')
        e=source.index(':= by',b)
        end=source.index('\n\n',e)
        assert source[b:e].count(x)==1
        mutant=source[:b]+source[b:e].replace(x,y).replace('theorem '+name+' ','theorem probe_'+name+' ')+source[e:end]+'\n\n'+source[b:]
        yield name,mutant,source[:e].count('\n')+1,source[:end].count('\n')+1
def validate(r,m,source,edits):
    assert r['sha256']==sha(source) and 'version 4.37.1,' in r['version'] and r['mathlib']==REV and r['olean']>0
    assert len(edits)==len(r['axioms'])==len(r['mutations'])==(24 if m=='Reduction' else 19)
    for (n,s,lo,hi),a,row in zip(cases(source,edits),r['axioms'],r['mutations']):
        assert a.startswith("'"+m+"."+n+"' ")
        if 'does not depend on any axioms' not in a:
            assert set(re.fullmatch(r".+ depends on axioms: \[(.*)\]",a)[1].split(', '))<={'Classical.choice','propext','Quot.sound'}
        assert row[:3]==[n,sha(s),1]
        diag=row[3]
        err=re.search(r'^<stdin>:(\d+):\d+: error',diag,re.M)
        assert err and lo<=int(err[1])<=hi and not re.search(r'timeout|unexpected token|unknown (identifier|module)|unknownIdentifier|overflow|maximum number|parser|declaration uses',diag,re.I),(n,diag)
def compile_module(m):
    source=Path(m+'.lean').read_text()
    edits=json.loads(Path(m+'.json').read_text())
    def lean(args,txt=None):
        return sp.run(['lean','-j2',*args],input=txt,text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
    version=sp.check_output(['lean','--version'],text=True).strip()
    p=lean(['-o',m+'.olean',m+'.lean'])
    assert not p.returncode and not p.stdout,p.stdout
    p=lean(['--stdin'],'import '+m+'\n'+'\n'.join('#print axioms '+m+'.'+n for n,_,_ in edits))
    assert not p.returncode,p.stdout
    r=dict(sha256=sha(source),version=version,mathlib=REV,olean=Path(m+'.olean').stat().st_size,axioms=p.stdout.splitlines(),mutations=[])
    for n,s,lo,hi in cases(source,edits):
        p=lean(['--stdin'],s)
        print(m,n,p.returncode,file=sys.stderr,flush=True)
        r['mutations'].append([n,sha(s),p.returncode,p.stdout])
    validate(r,m,source,edits)
    print(json.dumps(r,indent=2,ensure_ascii=False))

if __name__=='__main__':
    assert __debug__
    for m in ['Reduction','Bridge']:
        if '--build' in sys.argv:
            compile_module(m)
        else:
            validate(json.loads(Path(m+'.receipt.json').read_text()),m,Path(m+'.lean').read_text(),json.loads(Path(m+'.json').read_text()))
            print(m,'checked')
