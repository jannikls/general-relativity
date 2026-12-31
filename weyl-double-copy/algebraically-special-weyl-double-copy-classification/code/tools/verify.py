"""Check recorded evidence against the distributed inputs. Python standard library only."""
import hashlib
import re
from pathlib import Path
assert __debug__, 'run without optimization'
base=Path(__file__).resolve().parents[1]
def read(path):return (base/path).read_text()
def digest(path):return hashlib.sha256((base/path).read_bytes()).hexdigest()
def recorded(log,path):
    assert any(digest(path)+'  '+s in log.splitlines() for s in (Path(path).name,path)),(path,'missing digest')
def readrun(key):
    log=read('evidence/'+key+'.txt')
    assert log.endswith('Scratch removed\n')
    return log
lean=readrun('lean')
recorded(lean,'lean/Closure.lean')
assert 'Lean (version 4.37.1,' in lean
src=read('lean/Closure.lean')
theorems=re.findall(r'^theorem (\w+)',src,re.M)
axioms=re.findall(r"^'Curved\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",lean,re.M)
assert theorems==axioms==re.findall(r'^#print axioms Curved\.(\w+)$',src,re.M)
assert len(theorems)==len(set(theorems))==57
assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',src)
assert not re.search(r'warning:|error:|sorryAx',lean.split('baseline accepted')[0])
faults=re.findall(r'^REJECTED (\w+) .*\n\S+\.lean:(\d+):\d+: error:',lean,re.M)
assert len(faults)==len(set(n for n,v in faults))==16
for name,row in faults:
    start=src.index('theorem '+name+' ')
    pos=src.count('\n',0,start)+1
    end=src.count('\n',0,src.index('\n\n',start))+1
    assert pos<=int(row)<=end,name
assert 'Lean replay PASS' in lean
print('Lean 4.37.1: 57/57 names and axiom lists matched; 16 targeted rejections')
exact=readrun('algebra')
for name in ['held','kundt','null','static','wave']:
    for ext,folder in [('py','src'),('log','logs')]:
        file=name+'.'+ext
        recorded(read('logs/hashes.log'),folder+'/'+file)
        assert file+': OK' in exact
assert 'Five reference logs and rational input matched' in exact
for name in ['spin','optics','nonexp','controls','mutants']:
    recorded(exact,'checks/'+name+'.py')
for test in ['SPIN','OPTICS','KUNDT','CONTROLS','Exact replay']:
    assert test+' PASS' in exact
assert len(re.findall(r'^.+ REJECTED ValueError:',exact,re.M))==17
assert 'all 17 one-edit negative controls rejected' in exact
assert 'ok III polynomial slots' in exact and 'ok E(pa-ra)' in exact
assert '4Uxy^3' in read('PROOF.md') and 'EA=pu-2ru' in read('GENERIC_TYPE_I_AND_WAVES.md')
assert read('logs/static.log').count('domega [')==18
assert read('logs/wave.log').count('G[1]=1')==3
print('Exact: 5 output files and input matched; four independent checks passed; 17 targeted rejections')
proj=readrun('projections')
recorded(proj,'checks/projections.py')
assert re.findall(r'terminal residue (\d+)',proj)==['55','70','100']
assert 'Finite projection checks PASS' in proj
print('Kundt: three finite projection certificates matched')
for machine in ['arm','x86-a','x86-b']:
    data=readrun(machine)
    for f in ['balls.cpp','metrics.tsv']:recorded(data,'src/'+f)
    assert 'std::thread=2 internal=1' in data
    assert re.findall(r'^bits=(\d+) Curzon=6 ZV2=6 ZV3=6 inclusions=1976 exclusions=1968 PASS$',data,re.M)==['256','512']
variants=readrun('arm').split('REJECTED ')[1:]
assert [line.split()[0] for line in variants]==['radical','hessian','held']
assert all('ball failed' in v for v in variants)
print('Arb: 6/6 precision runs, each with 1976 inclusions and 1968 exclusions; 3 targeted rejections')
print('Recorded evidence PASS')
