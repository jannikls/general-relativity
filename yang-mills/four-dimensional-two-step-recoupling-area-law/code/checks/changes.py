"""Reseal after changing evidence to separate semantic checks from checksums."""
import hashlib,subprocess,re,sys
from pathlib import Path as P
def test(d,name,transform,expect):
 path=P(d,name)
 orig=path.read_bytes()
 seal=P(d,'SHA256SUMS')
 raw=seal.read_bytes()
 try:
  path.write_text(transform(orig.decode()))
  h=lambda t:hashlib.sha256(t).hexdigest().encode()
  assert orig!=path.read_bytes()
  seal.write_bytes(raw.replace(h(orig),h(path.read_bytes())))
  p=subprocess.run([sys.executable,'-B','verify.py'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
  result='REJECT' if p.returncode else 'ACCEPT'
  print(d,name,result,'expected',expect,p.stdout.splitlines()[-1][:150])
  assert result==expect
 finally:
  path.write_bytes(orig);seal.write_bytes(raw)
test('A','logs/nodeA.su2',lambda s:s.replace('54299724861','54299999999',1),'REJECT')
test('A','logs/nodeC.refined',lambda s:s.replace('54298522175','54300000001',1),'REJECT')
test('A','data/2430-quart.txt',lambda s:s.split('\n',1)[1],'REJECT')
test('A','logs/guards256',lambda s:'bogus\n'+s,'REJECT')
test('A','logs/nodeA.lift',lambda s:s.replace('551358','551359',1),'REJECT')
test('B','logs/nodeA.arb',lambda s:s.replace('0.793109','0.993109',1),'REJECT')
test('B','data/scan.csv',lambda s:re.sub(r'[^,]+,[^,]+,[^,]+\n','0,0,0\n',s,1),'REJECT')
test('B','data/scan.summary',lambda s:s.replace('\n2,4,1,','\n2,4,1,',1).split('\n',1)[0]+'\n'+re.sub(r'^((?:[^,\n]+,){7})[^,\n]+,',r'\g<1>999,',s.split('\n',1)[1],count=1),'REJECT')
test('A','logs/guards256',lambda s:s.replace('derivative','unverified',1),'REJECT')
