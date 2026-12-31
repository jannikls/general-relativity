"""Mutation trials in ephemeral copies of the comparator's dependencies, off target."""
import os,shutil,tempfile,subprocess,sys
from pathlib import Path
T=Path(os.environ.get('T','.'))
with tempfile.TemporaryDirectory() as path:
 p=Path(path)
 for key in ['logs','proof','results']:shutil.copytree(T/key,p/key)
 shutil.copyfile(T/'src/compare.py',p/'compare.py')
 
 def run():
  return subprocess.run([sys.executable,'-B','compare.py'],cwd=p,capture_output=True,text=True)
 assert run().returncode==0
 data={f:f.read_text() for f in (p/'results').glob('*.tsv')}
 first=next(iter(data))
 key='S5.0.joint.floor95'
 for label in ('disjoint','nonfinite','missing','duplicate','rename','common','repeat','wide'):
  for f,s in data.items():
   if f!=first and label!='common':continue
   line=next(l for l in s.splitlines() if l.startswith(key+'\t'))
   change={'disjoint':key+'\t0.03191','nonfinite':key+'\tnan','missing':'','duplicate':line+'\n'+line,'rename':'Invalid'+line,'common':key+'\t0.4','wide':key+'\t[0 +/- 100]'}
   if label=='repeat':s='RUN256\n'+key+'\t0.4\n'+s
   else:s=s.replace(line+'\n',change[label]+'\n' if change[label] else '',-1 if label=='common' else 1)
   assert s!=data[f]
   f.write_text(s)
  a=run()
  print(label, 'ACCEPT' if not a.returncode else 'REJECT',a.stderr.splitlines()[-1][:160] if a.stderr else 'pairwise test only')
  assert a.returncode!=0 and 'AssertionError' in a.stderr
  for f,s in data.items(): f.write_text(s)
 assert run().returncode==0
assert not p.exists()
print('Removed isolated mutation directory')
