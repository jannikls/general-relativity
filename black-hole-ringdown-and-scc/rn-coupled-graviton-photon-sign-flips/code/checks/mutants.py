"""Run in ephemeral copy only. Exercise the reducer separately from manifest verification."""
import re,sys,subprocess,hashlib
from pathlib import Path
assert Path.cwd().as_posix().startswith('/tmp/rnpress.')
def go():
 check=[sys.executable,'-B','src/verify.py']
 assert subprocess.run(check,stdout=subprocess.DEVNULL).returncode==0
 manifest=Path('SHA256SUMS')
 seal=manifest.read_text()
 p='data/seriesB/0.93843404816-1-1.log'
 h='data/seriesB.tsv';u='data/seriesB/edge-0.93843404816.log'
 def line(s,i,fun):
  rows=s.splitlines(True);rows[i]=fun(rows[i]);return ''.join(rows)
 def setfield(z,k,t):
  a=z.split(' ');a[k]=t;return ' '.join(a)
 def tsv(s,i,at,val):
  def replace(z):
   v=z.rstrip().split('\t');v[at]=val;return '\t'.join(v)+'\n'
  return line(s,i,replace)
 def changeball(z,i,new):
  a,b=list(re.finditer(r'\[[^]]+\]',z))[i].span()
  return z[:a]+new+z[b:]
 def test(name,f,fun,opt=False):
  f=Path(f);s=f.read_text();new=fun(s)
  assert new!=s
  f.write_text(new)
  try:
   cmd=check if not opt else check[:1]+['-O']+check[1:]
   proc=subprocess.run(cmd,capture_output=True,text=True)
   print(name,'ACCEPTED' if not proc.returncode else 'REJECTED',proc.stderr.strip().split('\n')[-1])
   if 'patched' in sys.argv:
    assert proc.returncode!=0
    manifest.write_text(seal.replace(hashlib.sha256(s.encode()).hexdigest()+'  ./'+str(f),hashlib.sha256(new.encode()).hexdigest()+'  ./'+str(f)))
    proc=subprocess.run(cmd,capture_output=True,text=True)
    print('  after changing manifest too','ACCEPTED' if not proc.returncode else 'REJECTED',proc.stderr.strip().split('\n')[-1])
  finally:
   f.write_text(s);manifest.write_text(seal)
 test('missing panel',p,lambda s:line(s,2,lambda z:''))
 test('missing panel under -O',p,lambda s:line(s,2,lambda z:''),True)
 test('wrong base',p,lambda s:s.replace('.0009765625','.001'))
 test('wrong channel',p,lambda s:line(s,4,lambda z:setfield(z,2,'2')))
 test('128 bits',p,lambda s:s.replace('512 .','128 .'))
 test('flip endpoint',p,lambda s:line(s,10,lambda z:changeball(z,0,'[1 +/- 1e-25]')))
 test('uncertainty spans zero',p,lambda s:line(s,9,lambda z:changeball(z,0,'[0 +/- 2]')))
 test('lost edge',u,lambda s:line(s,1,lambda z:''))
 test('nonpositive angular component',h,lambda s:tsv(s,1,9,'-1'))
 test('disjoint moment','data/moments-seriesA.log',lambda s:line(s,1,lambda z:changeball(z,3,'[0 +/- 1e-40]')))
 test('bad degree',p,lambda s:line(s,1,lambda z:setfield(z,6,'-1')))
 test('repeated panel',p,lambda s:line(s,3,lambda z:z+z))
 test('silently drop first panel',u,lambda s:line(s,0,lambda z:setfield(z,3,'-1')))
 test('declare whole mode without bound',u,lambda s:line(s,24,lambda z:setfield(z,3,'99')))
 test('negative edge cost',u,lambda s:line(s,0,lambda z:changeball(z,0,'[-1e-20 +/- 1e-25]')))
 test('unvalidated extra angular','data/extras.tsv',lambda s:tsv(s,1,10,'0'))
 test('zero moment inputs','data/moments-seriesB.log',lambda s:line(s,0,lambda z:changeball(z,0,'[0 +/- 1e-50]')))
 test('fabricated saved axiom report','logs/lean.log',lambda s:s.replace('Quot.sound','MyAxiom'))
 test('tiny counterfeit panel',p,lambda s:line(s,0,lambda z:changeball(z,0,'[0 +/- 1e-50]')))
 test('edge magnitude suppressed',u,lambda s:line(s,0,lambda z:changeball(z,0,'[1e-80 +/- 1e-83]')))
go()
