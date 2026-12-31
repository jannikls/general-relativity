from pathlib import Path
import csv,re,sys
from decimal import Decimal
from remote import run
mods='Grid Gap Limit Bridge More Moments Spectrum Lift Area Closure Gen'.split()
rows=[tuple(int(Decimal(s)*10**k) for s,k in zip(row,(6,6,12))) for row in list(csv.reader(open("data/layers.csv")))[1:] if Decimal(row[0])>=Decimal('1.01508') and Decimal(row[1])<=Decimal('1.016')]
assert len(rows)==92
extra='theorem added_cells : cover 1016000 54300000000 1015080 [\n  '+',\n  '.join(map(str,rows))+'] = true := by decide +kernel\n'
rows3=[tuple(map(int,s.split()[1:])) for s in Path('logs/nodeC.three').read_text().split('precision 512')[0].splitlines() if s.startswith('add ')]
assert len(rows3)==31
extra+='\ntheorem su3_cells : cover 2385391 54300000000 2384100 [\n  '+',\n  '.join(map(str,rows3))+'] = true := by decide +kernel\n'
Path('lean/Extra.lean').write_text('import Grid\nnamespace YM\nset_option maxRecDepth 8192\nset_option maxHeartbeats 2000000\n'+extra+'end YM\n')
files=['lean/'+x+'.lean' for x in mods+['Extra']]+['lean/check.sh','lean/lean-toolchain']
cmd='set -e; for m in '+' '.join(['Grid','Extra']+mods[1:])+'; do echo "$m"; bash check.sh -o "$m.olean" "$m.lean"; done'
from controls import controls,validate
names,starts=controls(mods+['Extra'])
files+=['lean/'+m+'.lean' for m in ['Audit','Controls','Mutants']]
cmd+='; bash check.sh Audit.lean; bash check.sh Controls.lean; if bash check.sh -DmaxErrors=100 Mutants.lean; then exit 77; fi'
run('leanhost',files,cmd,'logs/lean.log')
validate('logs/lean.log',names,starts)
