"""One-field probes against the evidence layer. No manifest regeneration or source writes."""
import pathlib,sys,re,io,contextlib
sys.path.insert(0,'src')
import verify as a
import monotone as m
read=a.read
cases=[
 ('cell azimuth', 'fine', r'^(CELL [0-9]+ )2 ',r'\g<1>-2 '),
 ('cell degree','fine',r'^(CELL [0-9]+ 2 )2 ',r'\g<1>23 '),
 ('panel join','fine',r'^(CELL 3 2 2 )\[[^]]+\] ',r'\g<1>0 '),
 ('empty quadrature','fine',r'^(CELL [^\n]+? )\d+ \d+ value=',r'\g<1>0 0 value='),
 ('invented radius','fine',r'^(CELL .* rad=).*',r'\g<1>1'),
 ('zero high tail','fine',r'^(TAIL 3 2 .* high=).*',r'\g<1>0'),
 ('zero low tail','fine',r'^(TAIL 2 2 .* low=).*? high=',r'\g<1>0 high='),
 ('inflated high charge','fine',r'^(TAIL 3 2 .* high=).*',r'\g<1>1'),
 ('tiny initial charge','fine',r'^PLAN 259 .*','PLAN 259 initial=[+/- 1e-30]'),
 ('soft mode power','soft',r'^(  l=2 .* gEv=).*',r'\g<1>0'),
 ('soft summed power','soft',r'^  sum=.*? tail<=',r'  sum=0 tail<='),
 ('zero far angular charge','integral-800',r'^(MODE 256 24 2 inf=).*? W=',r'\g<1>0 W='),
 ('negative omitted charge','spins',r'^(MODE 256 24 -2 .* high=).*? value=',r'\g<1>-1 value='),
 ('auxiliary cell degree','nodes-left',r'^(CELL [0-9]+ 2 )2 ',r'\g<1>23 '),
 ('auxiliary low charge','nodes-left',r'^(TAIL 2 2 .* low=).*? high=',r'\g<1>0 high='),
 ('tie mode label','ties',r'^(CELL [0-9]+ )2 ',r'\g<1>-2 '),
 ('Bernstein ordinate','monoreplay',r'^BERN 256 -45 .*','BERN 256 -45 0 0')]
for name,base,pat,to in cases:
 key=base+'-linux-A.log'
 data=read(key)
 def run(v):
  a.read=m.read=lambda k: v if k==key else read(k)
  try:
   with contextlib.redirect_stdout(io.StringIO()):
    if base=='fine':a.fine('linux-A')
    elif base=='nodes-left':
     for seg in v.split('BEGIN ')[1:]:m.measure(seg)
    elif base=='ties':m.ties()
    elif base=='monoreplay':m.replay('linux-A')
    else:a.coarse('linux-A')
  finally:a.read=m.read=read
 run(data)
 v,n=re.subn(pat,to,data,count=1,flags=re.M)
 assert n==1 and v!=data,name
 try:run(v)
 except (AssertionError,ValueError):print('REJECT',name)
 else:
  print('SURVIVES',name)
  assert '--strict' not in sys.argv
