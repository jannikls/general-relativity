"""Cross-check numerical statements against the distributed finite records."""
import json,re,hashlib,os
from pathlib import Path as P
from fractions import Fraction as Q
os.chdir(P(__file__).resolve().parents[1])
def read(path):return P(path).read_text()
def output(path):return json.loads(read(path+'.json'))['runs'][0]['stdout'][0]
def require(test):
    if not test:raise ValueError('inconsistent reference record')
tex=read('edition/manuscript.tex').replace(r'\,','')
def printed(n):
    require(str(n) in tex)
for pair in json.loads(read('independent/block.json')).values():
    for value in pair:printed('.%05d'%value)
for val in json.loads(read('independent/qnm.json'))['.215']['omega']:
    printed(val.lstrip('-0'))
require('identities=145 nonzero_controls=5 PASS' in output('analysis/knds'))
require(output('analysis/wave').endswith('WAVE PASS\n'))
ker=output('kernel/kernel')
require('Jordan_pairs=560' in ker and 'final_checks=611 controls=18' in ker)
rad=output('modes/radiation')
require('strict_bounds 640' in rad and 'identities 551 negative_controls 9' in rad)
row=json.loads(output('modes/rows').splitlines()[0])
require(row['predicates']['full_cover'] and row['rejected']['lower_row_sign'])
boxes=12*12*24
for k,n in [('boxes',boxes),('rows',boxes*2*2*3),('tails',boxes*2*2)]:
    lo,hi,b=row['balls'][k]
    require(lo==hi and lo*2**b==n)
    printed(n)
for n in [2*(640+1)+512,16*64*16*1794,128*128*64,256*4864,16*72**2+43*72+24,65*72+4,86064+4]:
    printed(n)
for k in ('paths','det'):
    fields=[r.split() for r in output('modes/'+k).splitlines()]
    printed(sum(int(f[1]) for f in fields))
    printed(sum(int(f[2]) for f in fields))
    for j in range(3,len(fields[0])):
        printed('.%012d'%min(int(f[j][1:].split(',')[0]) for f in fields))
for line in output('damping/damping').splitlines():
    if line.startswith(('B lower','B witness')):
        v,r=re.findall(r'[\d.]+(?:e-\d+)?',line)
        require(Q(v)-Q(r)>Q('.00272136')>Q('.002721')>Q('.00272'))
        if line.startswith('B witness'):require(Q('.00272652537')<Q(v)-Q(r)<Q(v)+Q(r)<Q('.00272652538'))
rec=read('lean/replay.log')
for line in rec.splitlines()[:8]:
    h,f=line.split('  ')
    require(hashlib.sha256(P('lean',f).read_bytes()).hexdigest()==h)
decls=re.findall(r'^(theorem|def) (\w+)',read('lean/Stability.lean'),re.M)
require([n for _,n in decls]==re.findall(r"^'Stability\.(\w+)' ",rec,re.M))
require(len(decls)==43 and 'SUCCESS 40 3 40' in rec and 'KERNEL-OK' in rec and 'ALL-MUTANT-TYPES-OK' in rec)
require([n for k,n in decls if k=='theorem']==re.findall(r'^REJECT (\w+)',rec,re.M))
require(all(set(a.split(', '))<={'Classical.choice','Quot.sound','propext'} for a in re.findall(r'depends on axioms: \[(.*?)\]',rec)))
print('Reference totals, printed bounds and Lean inventory passed')
