if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
"""Additional independent Lean statement tests. Originals supply previous lemmas only."""
from pathlib import Path
import re,sys
out=Path(sys.argv[1])
tests=[
 ('Geometry','half_pos','0 < d','0 > d'),
 ('Geometry','normalized','z x y a = 0','z x y a = 1'),
 ('Consequences','absolute_temperatures','|T L a m y|','|T L a m x|'),
 ('Consequences','off_warm_strict','L^2*j a m','L^2*(a*m)'),
 ('Consequences','warm_open',' < 1',' < 1/2'),
 ('Consequences','trial_radius','x^2+b*(1-b)','x^2+b*(1+b)'),
 ('Radiation','ratio_kerr',' = weight M a',' = 2*weight M a'),
 ('Radiation','lambda_reflection','= weight M a','= -weight M a'),
 ('Radiation','threshold','1+n','2+n'),
 ('Sharp','Strict_D5','Strict 2 t','Strict 2 (1+t)'),
 ('Horizons','lukewarm_closed','2*√','4*√'),
 ('Horizons','superradiant_occupation_pos',': 0 < G/',': 0 > G/')]
def generate(fault):
 s=''.join('import '+f+'\n' for f in ['Geometry','Radiation','Sharp','Consequences','Horizons'])
 s+='open Real MeasureTheory Set\nset_option maxHeartbeats 1000000\nset_option maxRecDepth 8192\n'
 spans={}
 for f,name,old,new in tests:
  code=Path(f+'.lean').read_text()
  a=re.search('^theorem '+name+r' .*?(?=\n\s*\n)',code,re.M|re.S)
  prefix=code[:a.start()]
  ns=re.findall(r'^namespace (\w+)',prefix,re.M)[-1]
  body=a.group().replace('theorem '+name,'theorem independent_'+name)
  if body.split(':= by')[0].count(old)<1: raise ValueError(name)
  if fault: body=body.replace(old,new,1)
  s+='namespace '+ns+'\n'
  if ns in ('Deficit','Radiation'):s+=re.findall(r'^variable .*',prefix,re.M)[-1]+'\n'
  spans[name]=(s.count('\n')+1,s.count('\n')+1+body.count('\n'))
  s+=body+'\nend '+ns+'\n'
 if len(sys.argv)==2:Path('Fault.lean' if fault else 'Baseline.lean').write_text(s)
 return spans
generate(False)
spans=generate(True)
if len(sys.argv)>2:
 msg=(out/'extra.errors').read_text()
 if re.search('unknown (identifier|constant|module)|unexpected token|timeout|heartbeats|timed out|stack overflow|maximum recursion',msg,re.I):raise ValueError(msg)
 lines=list(map(int,re.findall('^Fault.lean:([0-9]+):[0-9]+: error',msg,re.M)))
 for f,n,a,b in tests:
  lo,hi=spans[n]
  hit=[k for k in lines if lo<=k<=hi]
  if not hit:raise ValueError(n)
  print(f,n,repr(a),'->',repr(b),'REJECT',lo,hi,hit)
 if any(not any(l<=k<=h for l,h in spans.values()) for k in lines):raise ValueError(lines)
 print(len(tests),'of',len(tests),'rejected')
