"""Non-destructive negative tests of the exact audit. File changes are simulated in memory."""
import io,contextlib,re
from unittest.mock import patch
from verify import audit,require,Path
actual=Path.read_text
def challenge(tag,name,trans,token):
 old=actual(Path(name))
 new=trans(old)
 require(new!=old,'inactive perturbation',name)
 def read(self,*args,**kw):
  return new if self==Path(name) else actual(self,*args,**kw)
 with patch.object(Path,'read_text',read),contextlib.redirect_stdout(io.StringIO()):
  try:audit()
  except (ValueError,IndexError) as e:
   require(token in str(e),'unexpected rejection',tag,str(e))
   why=token
  else:raise RuntimeError('mutation accepted '+tag)
 print('REJECT',tag,why)
with contextlib.redirect_stdout(io.StringIO()):audit()
print("clean audit passed")
def replace(a,b):return lambda s:s.replace(a,b,1)
data='logs/arm/256.'
challenge('absent interval',data+'4.cover',replace('row 0 0 20 ','omit 0 0 20 '),'missing rows')
challenge('duplicate interval',data+'4.cover',replace('row 0 20 40 ','row 0 0 20 '),'(0, 0, 20)')
challenge('reduced gain',data+'4.cover',lambda s:re.sub(r'row 0 0 20 \[.*?\]','row 0 0 20 0',s,count=1),'inconsistent decomposition')
challenge('overspent exterior',data+'2.exterior',lambda s:re.sub(r'first_charge .*','first_charge 0.0001',s),'budget')
challenge('wrong precision',data+'1.angular',replace('bits 256','bits 128'),'angular')
challenge('missing last tower block',data+'sum',lambda s:re.sub(r'above4095 \[.*?\]','above4095 0',s,count=1),'tower weight')
challenge('wrong multiplicity',data+'sum',replace('level 1 2 2 ','level 1 2 1 '),'multiplicity')
challenge('broken limit table','data/rows.txt',replace('16712','16713'),'published rows')
challenge('damaged compiler evidence','logs/lean.log',replace('mutation exit 1','mutation exit 0'),'mutation total')
challenge('incorrect log budget',data+'complex',lambda s:re.sub(r' total .*',' total 1e-23',s),'budget')
challenge('omitted seam endpoint','data/ledger.tsv',lambda s:s.replace('0\t3500\t3600','0\t3500\t3599'),'ledger mismatch')
challenge('missing interpolation sample',data+'sum',replace('sample 4 247 ','skipped 4 247 '),'samples')
print('PASS 12 independent audit failures detected')
