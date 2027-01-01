import os,sys,shutil,runpy,io,contextlib,hashlib,re,json
from pathlib import Path
import tempfile
if not __debug__:
 raise SystemExit('Assertions required')
src=Path(__file__).resolve().parents[1]
scratch=tempfile.TemporaryDirectory()
dest=Path(scratch.name)/'test'
results=[]
shutil.copytree(src,dest)
os.chdir(dest)
a=Path('SHA256SUMS')
manifest=a.read_bytes()
rows=[Path(l.split('  ')[1]) for l in a.read_text().splitlines()]
def sumup():
 a.write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in rows))
def case(tag):
 sys.argv=['verify.py']
 o=io.StringIO()
 try:
  with contextlib.redirect_stdout(o),contextlib.redirect_stderr(o):
   runpy.run_path('verify.py',run_name='__main__')
  val='PASS' if 'PASS.' in o.getvalue() else 'other'
 except (Exception,SystemExit) as ex:val='reject '+type(ex).__name__
 print(tag,val,flush=True)
 results.append(val)
case('clean')
for p in rows+[a]:
 b=p.read_bytes()
 p.write_bytes(b+b'\n')
 case('edit-'+str(p))
 p.write_bytes(b)
a.write_bytes(manifest.replace(b'\n',b'\r\n'));case('crlf-manifest');a.write_bytes(manifest)
for p in ('extra.md','.staged.md'):
 f=Path(p);f.touch();case('add-'+p);f.unlink()
f=Path('README.md');f.unlink();case('removeREADME');f.symlink_to(src/f);case('symlinkREADME');f.unlink();shutil.copyfile(src/f,f)
f=Path('dangling');f.symlink_to('absent');case('dangling');f.unlink()
for item in ['allQ','omit','huge','malformed','bit','load','radius','axes','metadata','extra-axioms','relabel','wide-span','resign-prose']:
 if item in ['allQ','omit','huge','malformed','bit','load','radius']:
  for p in Path('evidence/three_hosts').glob('*.log'):
   t=p.read_text()
   if item=='allQ':t=re.sub('^PDG.Qstar .*','PDG.Qstar 42',t,flags=re.M)
   if item=='omit':t=re.sub('^Reference.mass_kg .*\n','',t,flags=re.M)
   if item=='huge':t=re.sub('^box.Qstar .*','box.Qstar [0 +/- 9e99]',t,flags=re.M)
   if item=='malformed':t=re.sub('^slow (.*)\\]$',r'slow \1 +/- 100]',t,flags=re.M)
   if item=='bit':t=re.sub('^witness.bits_lower .*','witness.bits_lower 18201000000000',t,flags=re.M)
   if item=='load':t=re.sub('^load.bits_upper .*','load.bits_upper 9000000000001',t,flags=re.M)
   if item=='radius':t=re.sub('^ramp.r_upper_m .*','ramp.r_upper_m 99',t,flags=re.M)
   assert t!=p.read_text()
   p.write_text(t)
 elif item in ['axes','wide-span','extra-axioms','relabel']:
  p=Path('evidence/lean/lean.log');t=p.read_text()
  if item=='axes':t=t.replace('Quot.sound','sorryAx',1)
  if item=='wide-span':t=re.sub('^REJECT (\\w+) \\d+ \\d+ ',r'REJECT \1 1 500 ',t,flags=re.M)
  if item=='extra-axioms':t=t.replace('mutant SHA256',"'X.y' depends on axioms: [extra]\nmutant SHA256")
  if item=='relabel':t=t.replace('weight_zero','weight_one')
  p.write_text(t)
 elif item=='metadata':Path('evidence/more.json').write_text('[]')
 else:Path('README.md').write_text('edited')
 sumup();case('rehashed-'+item)
 for p in rows:shutil.copyfile(src/p,p)
 a.write_bytes(manifest)
case('restored')


assert len(results)==64 and results[0]==results[-1]=='PASS' and all(v.startswith('reject') for v in results[1:-1])
import subprocess
for args,env in [(['-O'],{}),(['-OO'],{}),([],{'PYTHONOPTIMIZE':'1'})]:
 p=subprocess.run([sys.executable,'-B',*args,'verify.py'],env={**os.environ,**env},capture_output=True)
 assert p.returncode and b'requires assertions' in p.stderr
assert subprocess.run([sys.executable,'-B','verify.py','--unknown'],capture_output=True).returncode
os.chdir(src)
scratch.cleanup()
print('PASS.',len(results)-2,'ordinary mutations rejected, three optimized invocations and unknown option refused')
