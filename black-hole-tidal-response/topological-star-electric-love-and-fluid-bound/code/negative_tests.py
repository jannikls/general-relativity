"""Test on an isolated copy. No record in the original directory is rewritten."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import os,shutil,tempfile
from pathlib import Path
import sys
scratch=tempfile.TemporaryDirectory()
for f in ('balls','roots','cover','verify_records'):
    shutil.copy(f+'.py',scratch.name)
shutil.copytree('logs',Path(scratch.name)/'logs')
os.chdir(scratch.name)
sys.path.insert(0,scratch.name)
import subprocess,sys
from pathlib import Path
def run(path,opt=False):
    p=subprocess.run([sys.executable]+(['-O'] if opt else [])+[path,'256'],text=True,capture_output=True,timeout=90)
    if p.returncode:
        last=p.stderr.strip().splitlines()[-1]
        assert last.startswith('AssertionError') or (opt and 'require Python assertions' in last),p.stderr
        return 'reject'
    return 'accept'
assert run('verify_records.py')=='accept'
print('control OK')
for name,log,a,b in [
 ('tile gap','256','tile 12 25','tile 13 25'),
 ('point changed','256','1.83547905','1.93547905'),
 ('root sign','roots-256','[-5.752','[5.752'),
 ('low bound','256','[0.170051510','[0.120051510'),
 ('high bound','256','[0.279998376','[0.379998376'),
 ('truncation','256','N 1700','N 17'),
 ('empty piece','256','pieces 358','pieces 0'),
 ('node count','256','nodes 48','nodes 47'),
 ('duplicate point','256','point 1 /100','point 10 /100'),
 ('wrong scale','256','1.22365270','2.22365270'),
 ('wrong factor','roots-256','1049.905044','4049.905044'),
 ('wrong host','256','arm64','x86_64')]:
    p=Path('logs/A-'+log+'.log')
    data=p.read_text()
    assert a in data
    try:
        p.write_text(data.replace(a,b,1))
        y=run('verify_records.py')
        print(name,y)
        assert y=='reject'
    finally:p.write_text(data)
# Live verifier failures, separate from transcript tests.
base=Path('balls.py').read_text().split('if __name__')[0]
probe='\nctx.prec=256\nlove(rat(1,2),260,rat(55,100),rat(93,100))\n'
root=Path('roots.py').read_text()
for name,code,a,b in [('beta',base+probe,'-3*s*s/20','-4*s*s/20'),
   ('charge coupling',base+probe,'18*s*w','17*s*w'),
   ('insufficient tail order',base+probe,',260,',',12,'),
   ('outside disk',base+probe,'rat(93,100)','rat(40,100)'),
   ('wrong scalar match',root,'Y=6*(1-C)','Y=7*(1-C)'),
   ('wrong axial match',root,'Y=(3-4*C)','Y=(3-5*C)'),
   ('causal bound weakened',root,'Q(81,37120)','Q(81,47120)')]:
    assert a in code
    Path('probe.py').write_text(code)
    assert run('probe.py')=='accept'
    Path('probe.py').write_text(code.replace(a,b,1))
    outcome=run('probe.py')
    print(name,outcome)
    assert outcome=='reject'
for file in ['balls.py','roots.py','cover.py']:
    assert run(file,True)=='reject'
assert run('verify_records.py',True)=='reject'
print('optimization guards x4 OK')
from balls import ctx,rat as fraction
def frac(n):return fraction(n,100)
import balls
ctx.prec=256
M=balls.love(frac(88),900,frac(55),frac(93),major=True)
code=Path('cover.py').read_text().split("if __name__")[0]
for orig,repl in [('',''),('ratio>rat(17','ratio>rat(27'),('ratio<rat(28','ratio<rat(19'),
                  ('total+=dx','total+=dx/2'),('den<0','den>0')]:
    env={}
    if orig:assert code.count(orig)==1
    exec(code.replace(orig,repl,1),env)
    try:env['tile'](40,52,M)
    except AssertionError:
        assert orig
        print('live tile rejection',orig,'to',repl)
    else:assert not orig
print('PASS')
