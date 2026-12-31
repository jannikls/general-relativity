from pathlib import Path
import csv,re,sys
from decimal import Decimal
from remote import run
mods='Grid Gap Limit Bridge More Moments Spectrum Lift Area Closure Gen Recouple'.split()
def added(group):
 two=group==2
 start=1016000 if two else 2385391
 rows=[]
 for line in Path('logs/nodeA.'+('su2' if two else 'refined')).read_text().splitlines():
  if line.startswith(('bits 512','precision 512')):break
  tag='cell 2 ' if two else 'add '
  if line.startswith(tag):
   l,r,u=map(int,line[len(tag):].split())
   if u>54300000000:break
   assert l==start and r>l and u>=0
   rows.append((l,r,u))
   start=r
 assert rows
 return rows
def theorem(group):
 out=''
 rows=added(group)
 for n in range(0,len(rows),100):
  q=rows[n:n+100]
  label=('added_cells' if group==2 else 'su3_cells')+(str(n) if n else '')
  out+=f'\ntheorem {label} : cover {q[-1][1]} 54300000000 {q[0][0]} [\n  '+',\n  '.join(map(str,q))+'] = true := by decide +kernel\n'
 return out
extra=theorem(2)+theorem(3)
Path('lean/Extra.lean').write_text('import Grid\nnamespace YM\nset_option maxRecDepth 8192\nset_option maxHeartbeats 2000000\n'+extra+'end YM\n')
files=['lean/'+x+'.lean' for x in mods+['Extra']]+['lean/check.sh','lean/lean-toolchain']
cmd='set -e; for m in '+' '.join(['Grid','Extra']+mods[1:])+'; do echo "$m"; bash check.sh -o "$m.olean" "$m.lean"; done'
from controls import controls,validate
names,starts=controls(mods+['Extra'])
files+=['lean/'+m+'.lean' for m in ['Audit','Controls','Mutants']]
cmd+='; bash check.sh Audit.lean; bash check.sh Controls.lean; if bash check.sh -DmaxErrors=100 Mutants.lean; then exit 77; fi'
run('leanhost',files,cmd,'logs/lean.log')
validate('logs/lean.log',names,starts)
