"""Positive controls precede isolated one-statement negative compilations."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
import sys, subprocess, re, json, os, hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P=Path
lean=os.environ['lean']
laws=P('Laws.lean').read_text()
series=P('Series.lean').read_text()
tests=[]
for name,bad,why in json.loads(P('cases.json').read_text()):
    if ' * (0) * 1 =' in bad:continue
    original=next(l for l in series.splitlines() if l.startswith('theorem '+name+' '))
    assert original!=bad
    tests.append((name,original,bad,why))
for key,old,new in [('scalar_ratio','-637/5','637/5'),('weyl_ratio','9079/40','9078/40'),
 ('photon_ratio','-9149/10','-9148/10'),('amp_even_weyl','29/175','-29/175'),
 ('amp_even_photon','116/175','132/175'),('matter_six','-1/105840','1/105840'),
 ('matter_eight','-9119','-9118'),('cubic_d','-4/315','4/315'),
 ('neutrino_correction','-2*six','2*six'),('photon_first','8/315-2','8/315-1'),
 ('scalar_second','-13/43200','13/43200'),('weyl_second','-1297','1297')]:
    good=next(l for l in laws.splitlines() if l.startswith('theorem '+key+' '))
    assert good.count(old)==1
    tests.append((key,good,good.replace(old,new),old+' → '+new))
prefix='import Laws\nopen KerrHeat\nset_option maxHeartbeats 1500000\nset_option maxRecDepth 8192\nnamespace Probe\n'
folder=P('probes')
folder.mkdir(exist_ok=True)
def compile_one(key,body):
    f=folder/(key+'.lean')
    f.write_text(prefix+body+'\nend Probe\n')
    p=subprocess.run([lean,'-j1',str(f)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=160)
    return p.returncode,p.stdout,hashlib.sha256(f.read_bytes()).hexdigest()
code,log,_=compile_one('Positive','\n'.join(g for _,g,_,_ in tests))
assert code==0 and not log,(code,log[:1600])
def run(row):
    name,good,bad,why=row
    code,msg,sha=compile_one(name,bad)
    ok=code==1 and re.search(r'\.lean:6:\d+: error',msg) and re.search(
        r'unsolved goals|decide.*failed|reduced to.*false|False|is false',msg,re.S|re.I)
    assert ok and not re.search(r'unknown identifier|unexpected token|maximum recursion|maximum number|timeout|failed to synthesize|unknown constant',msg,re.I),(name,msg[:1200])
    return dict(name=name,change=why,source_sha256=sha,exit=code,diagnostic=msg[:600])
with ThreadPoolExecutor(2) as pool:
    results=list(pool.map(run,tests))
assert len(results)==len({r['name'] for r in results})==51
P('../certificates/mutations.json').write_text(json.dumps({'positive_control':code,'rejections':results},indent=2)+'\n')
print(len(results),'live proof failures at the mutated statements')
