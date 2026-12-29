"""Run in a working copy with the pinned Lake environment. Default checks the recorded run."""
from pathlib import Path
import hashlib, os, sys, json, re, subprocess as sp
if not __debug__:raise SystemExit('Enable assertions')
src=Path(__file__).resolve().parent
os.chdir(src)
os.environ.update(LEAN_NUM_THREADS="2",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",GRPROOF_LOCAL_MAX_THREADS="2",MODAL_PROFILE="personal")
changes={
'coefficients':('29/24','30/24'),
'square_modes':('p*q *','2*p*q *'),
'even_rows':('(-3)*sinRow','(-2)*sinRow'),
'feedback':('q*sinRow','2*q*sinRow'),
'shift_action':('q * Real.sin d','q * Real.cos d'),
'angular_balance':('2*A - D','3*A - D'),
'cap_tests':('8/10','83/100'),
'inverse_integral':('1/(2*d)','1/(4*d)'),
'projected_force_integral':('3*c/4','5*c/4'),
'positive_detuning':('Gv ≤ G','Gv ≤ G + 1'),
'peak_tangent':('5/2*','7/3*'),
'radial_absorb':('8*(1+K)','2*(1+K)'),
'linearized_modes':('2*q/12','3*q/12'),
'divided_source':('L*(v+ε*z)','L*(v-ε*z)'),
'fast_divisor':('1/2 ≤','3/5 ≤'),
'quartic_feedback':('= 6*δ','= 7*δ'),
'displayed_numerator':('738557 <','738559 <'),
'shifted_numerator':('6513 :=','6510 :='),
'moment_step':('2*j+2','2*j+3')}
def prep():
 s=(src/'Breathers.lean').read_text()
 decl=re.findall(r'^(theorem|def) (\w+)',s,re.M)
 assert len(decl)==112 and sum(k=='theorem' for k,n in decl)==90
 good=bad='import Breathers\nopen Breathers Real MeasureTheory Filter Topology\nnoncomputable section\nnamespace Blind\n'
 loc={}
 for name,(a,b) in changes.items():
  stmt=s.split('theorem '+name+' ',1)[1].split('\n\n')[0]
  assert a in stmt.split(':= by')[0] or a.endswith(':=')
  stmt='theorem '+name+' '+stmt+'\n\n'
  good+='namespace Case_'+name+'\n'
  bad+='namespace Case_'+name+'\n'
  low=good.count('\n')+1
  good+=stmt
  bad+=stmt.replace(a,b,1)
  loc[name]=[low,good.count('\n')-1]
  good+='end Case_'+name+'\n'
  bad+='end Case_'+name+'\n'
 return decl,good,bad,loc
def run():
 decl,good,bad,loc=prep()
 with open('local.log','w') as log:
  def record(line):
   print(line,file=log,flush=True)
  def command(cmd,ok=True):
   record('$ '+cmd)
   status=sp.run(cmd.split(),stdout=log,stderr=sp.STDOUT).returncode
   assert (status==0)==ok,(cmd,status)
  for kind,body in [('Control',good),('Fault',bad)]:
   Path('Blind'+kind+'.lean').write_text(body)
  for name in ('BlindFault.lean','BlindControl.lean','Breathers.lean','CheckAxioms.lean','lake-manifest.json','lakefile.toml','lean-toolchain'):
   record(hashlib.sha256(Path(name).read_bytes()).hexdigest()+'  '+name)
  command('lake env lean --version')
  command('lake build Breathers')
  for p in json.loads(Path('lake-manifest.json').read_text())['packages']:
   path=Path('.lake/packages')/p['name']
   rev=sp.check_output(['git','rev-parse','HEAD'],cwd=path,text=True).strip()
   assert rev==p['rev']
   sp.run(['git','diff','--quiet','HEAD','--'],cwd=path,check=True)
   record(p['name']+' '+rev)
  record(hashlib.sha256(Path('.lake/build/lib/lean/Breathers.olean').read_bytes()).hexdigest()+'  Breathers.olean')
  command('lake env lean CheckAxioms.lean')
  command('lake env leanchecker --verbose Breathers')
  record('KERNEL_OK')
  command('lake env leanchecker --fresh --verbose Breathers')
  record('FRESH_OK')
  command('lake env lean BlindControl.lean')
  record('CONTROLS_OK')
  command('lake env lean BlindFault.lean',False)
  record('REJECTED')
def check():
 decl,good,bad,loc=prep()
 s=Path('local.log' if '--live' in sys.argv else 'replay.log').read_text()
 for name in ['CheckAxioms.lean','lake-manifest.json','lakefile.toml','lean-toolchain']:
  assert hashlib.sha256(Path(name).read_bytes()).hexdigest() in s
 assert all(p['rev'] in s for p in json.loads((src/'lake-manifest.json').read_text())['packages'])
 assert not re.search(r'\b(sorry|axiom|admit|native_decide|unsafe|implemented_by)\b',(src/'Breathers.lean').read_text())
 for key in ['version 4.37.1','KERNEL_OK','FRESH_OK','CONTROLS_OK','REJECTED',hashlib.sha256(good.encode()).hexdigest(),hashlib.sha256(bad.encode()).hexdigest(),hashlib.sha256((src/'Breathers.lean').read_bytes()).hexdigest()]:assert key in s,key
 for k,n in decl:
  line=next(l for l in s.splitlines() if "'Breathers."+n+"'" in l)
  assert 'does not depend on any axioms' in line or ('depends on axioms:' in line and set(line.split('[')[1].split(']')[0].split(', '))<={'propext','Quot.sound','Classical.choice'}),line
 errors=re.findall(r'BlindFault.lean:(\d+):\d+: error[^\n]*',s)
 assert len(errors)==len(loc)
 for msg in re.findall(r'BlindFault.lean:.*error.*',s):
  assert any(t in msg for t in ['unsolved goals','linarith failed','ring failed']),msg
 for n,(a,b) in loc.items():
  assert any(a<=int(i)<=b for i in errors),n
  print('Lean rejected',n,*changes[n])
 assert not re.search(r'unknown identifier|unexpected token|timeout|maximum heartbeats|declaration uses .sorry.|type mismatch',s,re.I)
 print('Lean 4.37.1 builds + both kernel replays, 90 + 22 standard axioms only,',len(loc),'paired trials')
if __name__=='__main__':
 if '--live' in sys.argv:run()
 check()
