"""Run in a disposable copy with a populated LEAN_PATH including the current directory."""
import hashlib, json, os, re, subprocess as sp
from pathlib import Path
assert __debug__
names=[]
modules="Match Dispersion Link Rate Contact Cuts Flux Midpoint Mode Moments Visits".split()
def lean(*args,bad=False):
    p=sp.run(['lean','-j2',*args],capture_output=True,text=True,timeout=420)
    assert p.returncode==int(bad) and not p.stderr and (bad or 'warning:' not in p.stdout),(args,p.stdout[:1500],p.stderr)
    return p.stdout
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def trial(i,t):
    k,n,x,y=t
    s=Path(k+'.lean').read_text()
    if isinstance(n,int):
        a=b=n
        assert x in s
        m=s.replace(x,y,1)
    else:
        pos=s.index('theorem '+n+' ')
        start=s.index(':= by',pos)
        end=s.index('\n\n',start)
        a,b=s[:start].count('\n')+1,s[:end].count('\n')+1
        if i<17:
            assert s.count(x)==1
            m=s.replace(x,y)
        else:
            assert s[pos:start].count(x)==1
            ns=re.search('^namespace (\\w+)',s,re.M)[1]
            m=s[:pos]+s[pos:start].replace(x,y)+s[start:end]+'\nend\nend '+ns+'\n'
    return m,a,b
if __name__=='__main__':
    version=lean('--version').strip()
    assert 'version 4.37.1,' in version
    print(version)
    for k in modules:
        s=Path(k+'.lean').read_text()
        assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|implemented_by|extern|partial|opaque)\b',s)
        ns=re.search('^namespace (\\w+)',s,re.M)[1]
        names.extend(ns+'.'+t for t in re.findall(r'^theorem (\S+)',s,re.M))
        assert not lean('-o',k+'.olean',k+'.lean')
        print('compiled',k,digest(s),flush=True)
    assert len(set(names))==len(names)==86
    Path('Inspect.lean').write_text(''.join('import '+k+'\n' for k in modules)+''.join('#print axioms '+q+'\n' for q in names))
    log=lean('Inspect.lean')
    for q in names:
        m=re.search("'"+re.escape(q)+r"' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",log)
        assert m and (not m[1] or set(m[1].split(', '))<={'Classical.choice','propext','Quot.sound'}),q
        print(m[0])
    tests=json.loads(Path('tests.json').read_text())
    for i,t in enumerate(tests):
        s,a,b=trial(i,t)
        Path('Fault.lean').write_text(s)
        log=lean('Fault.lean',bad=True)
        m=re.search(r'Fault.lean:(\d+):\d+: error[^\n]*',log)
        assert m and a<=int(m[1])<=b and not re.search('timeout|unexpected token|unknown identifier|unknownIdentifier|failed to synthesize|maximum heartbeats|maximum recursion depth',log,re.I),(t,a,b,log[:700])
        print('reject',i,t[0],digest(s),m[0],flush=True)
    print('PASS',len(names),'axiom queries and',len(tests),'negative tests')
