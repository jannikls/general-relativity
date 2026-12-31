from pathlib import Path
import subprocess,sys
def run(f,args,tag):
    r=subprocess.run([sys.executable,'-O','checks/'+f+'.py',*args],capture_output=True,text=True)
    print(tag,r.returncode,r.stderr.splitlines()[-1:] or 'ACCEPT')
    if not r.returncode:raise RuntimeError('unexpected '+tag)
s=Path('logs/arm/256.sum').read_text()
run('tower',[],'no arguments')
for test,lines in [('no aggregates',[x for x in s.splitlines() if not x.startswith('aggregate ')]),('dup sample',s.splitlines()+[next(x for x in s.splitlines() if x.startswith('sample '))])]:
    Path('damaged.sum').write_text('\n'.join(lines)+'\n')
    run('tower',['damaged.sum'],test)
p=Path('logs/lean.log')
original=p.read_text()
try:
    p.write_text(original.replace('depends on axioms:','omitted dependency list:',1))
    run('verify',[],'malformed axiom inventory')
finally:
    p.write_text(original)
