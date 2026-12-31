import os,subprocess,sys,re
from pathlib import Path
if not __debug__: raise SystemExit('Verification requires Python assertions')
result=subprocess.run([sys.executable,'-B','src/assemble.py'],check=True,capture_output=True)
assert Path('data/closure.txt').read_bytes()==result.stdout
print(result.stderr.decode().split('3740 ')[0],end='',flush=True)
print('All 27 intervals and cutoff lists reproduced from task files and rows',flush=True)
for path in ('logs/part1-A.log','logs/part2-A.log','logs/part3-A.log','logs/credit.log','logs/sector.log'):
 assert ' ERROR ' not in Path(path).read_text()
def rows(name):
 return [tuple(map(int,re.findall('[0-9]+',s)))for s in Path('lean/'+name+'.lean').read_text().splitlines()if s.startswith('  ⟨') and s[3].isdigit()][:8]
old,new=rows('Joined'),rows('Bridge')
assert len(old)==len(new)==8
for i,(u,v)in enumerate(zip(old,new)):
 assert max(7480000,u[0])==v[0] and u[1]==v[1] and u[3:7]==v[3:7]
 assert v[2]==[2431000,2335000,2241000,2150000,1459000,1350000,1244000,1244000][i]
 assert v[2]-sum(v[3:7])==v[7]
print('All four graviton charge columns inherited verbatim',flush=True)
import transcripts
