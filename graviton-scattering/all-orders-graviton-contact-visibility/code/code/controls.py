"""Isolated package copies only. Never run this in the original package."""
import os,sys,subprocess
from pathlib import Path
if not Path(".test-copy").is_file():raise SystemExit("use the test driver")
phase='after'
def run(name,entry='reconcile',args=(),cwd='.',path=None,change=None,good=False):
    p=Path(path) if path else None
    if p:
        old=p.read_text()
        new=change(old)
        if old==new:raise ValueError(name)
        p.write_text(new)
    try:
        for mode in ('','-O','-OO'):
            cmd=['python3','-B']+([mode] if mode else [])+[str(Path('code/'+entry+'.py').resolve())]+list(args)
            out=subprocess.run(cmd,cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env={k:v for k,v in os.environ.items() if k!='PYTHONOPTIMIZE'})
            ok=out.returncode==0
            print(name,mode or 'normal','exit',out.returncode,'expected' if ok==good else 'UNEXPECTED',out.stdout.strip().splitlines()[-1][:160],flush=True)
            if ok and name=='valid': 
                if out.stdout!=Path('logs/summary.txt').read_text():raise ValueError('bad summary')
            if phase=='after' and ok!=good:raise RuntimeError(name)
    finally:
        if p:p.write_text(old)
def first(s,fn):
    a,b=s.split('\n',1);return fn(a)+'\n'+b
def replace_at(s,i,x):
    w=s.split();w[i]=x;return ' '.join(w)
det='logs/A.det'
run('valid',good=True)
run('residue',path=det,change=lambda s:first(s,lambda a:replace_at(a,6,'0')))
run('family',path=det,change=lambda s:s.replace('base','fake',1))
run('duplicate',path=det,change=lambda s:s.splitlines()[0]+'\n'+s)
run('missing-moduli',path=det,change=lambda s:first(s,lambda a:' '.join(a.split()[:6]+a.split()[-1:])))
run('duplicate-dim',path='logs/dimensions.txt',change=lambda s:s.splitlines()[0]+'\n'+s)
run('precision',path='logs/B.arb',change=lambda s:s.replace('512 bits','256 bits'))
run('radius',path='logs/B.arb',change=lambda s:s.replace('2.11e-65','-2.11e-65'))
run('pivot-index',path='logs/B.pivots',change=lambda s:s.replace('pivot 0 ','pivot 999 ',1))
run('extra-axiom',path='logs/axioms.log',change=lambda s:s.replace('propext','Rogue',1))
run('drop-mutant',path='logs/mutations.log',change=lambda s:s.replace('REJECT 1 ','IGNORE 1 ',1))
run('cycles-wrong','cycles',cwd='logs',path='logs/dimensions.txt',change=lambda s:first(s,lambda a:replace_at(a,3,'999')))
Path('empty').write_text('')
Path('dimensions.txt').write_text(Path('logs/dimensions.txt').read_text())
run('no-graphs','rational',args=('empty','34'))
run('wrong-order','boundary',args=('113',),path='code/boundary.py',change=lambda s:s.replace('==4-k','==5-k'))
run('negative-count','character',path='code/character.py',change=lambda s:s.replace('total=0','total=-999999'))
