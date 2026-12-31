"""Generate controls independently. Use Lean only from the pinned existing toolchain."""
from pathlib import Path
import os,subprocess,re
from collections import Counter
os.chdir("lean")
exe=os.environ.get("L","lean")
packages=Path(os.environ["M"])/".lake/packages"
os.environ["LEAN_PATH"]=":".join(["."]+[str(p) for p in sorted(packages.glob('*/.lake/build/lib/lean'))])
def check(cond,label):
    if not cond: raise RuntimeError(label)
def run(*argv,ok=True):
    print("lean",*argv)
    p=subprocess.run([exe,'-j2',*argv],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    print(p.stdout)
    check((p.returncode==0)==ok and p.returncode in (0,1),argv)
    return p.stdout
check("version 4.37.1," in run("--version"),'version')
src=Path("Audit.lean").read_text()
check(not re.search(r'\b(sorry|sorryAx|admit|axiom|unsafe|native_decide|implemented_by)\b',src),'admission')
names=re.findall(r'^theorem (\w+)',src,re.M)
check(len(set(names))==len(names)==61,'theorems')
run('-o','Audit.olean','Audit.lean')
head='import Audit\nopen WeylAudit\nset_option maxRecDepth 8000\n'
def make(name,body):
    p=Path(name+'.lean')
    p.write_text(head+'\n'.join(body)+'\n')
    return str(p)
out=run(make('Axioms',['#print axioms WeylAudit.'+s for s in names]))
got=[]
for line in out.splitlines():
    m=re.fullmatch(r"'WeylAudit\.(\w+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)",line)
    check(m,line)
    got.append(m[1])
    if m[2]: check(set(m[2].split(', '))<={'propext','Quot.sound','Classical.choice'},line)
check(got==names,'axiom output')
def table(f,n):
    t=[s.split('|') for s in Path(f+'.tsv').read_text().splitlines()]
    check(len(t)==len(set(x[0] for x in t))==n,f)
    return t
def negative(name,lines,pattern):
    out=run(make(name,lines),ok=False)
    hits=re.findall(r'^'+name+r'\.lean:(\d+):\d+: error: (.+)$',out,re.M)
    check(Counter(int(i) for i,_ in hits)==Counter(range(4,4+len(lines))),hits)
    check(all(pattern in msg for _,msg in hits) and out.count('error:')==len(lines),hits)
examples=table('cases',22)
run(make('Good',[f'example : {a} := by decide' for _,a,b in examples]+[f'example : ¬ ({b}) := by decide' for _,a,b in examples]))
negative('Bad',[f'example : {b} := by decide' for _,a,b in examples],'decide')
# Concrete counterexamples in parameter order, independent of omega diagnostics.
wits={'orders':[0,0,1,1],'badBlock':[0,0,-1],'goodBlock':[1,1,1],'growthCut':[5,4],
 'mixedShift':[0],'fourFloor':[0,1],'fourImpossible':[3],'fifthFloor':[1],'triple':[1,1,2],
 'noLow':[4,4,4],'linearMin':[1,-1],'denominator':[1,0,-1],'sixTwelve':[4,4,-3,0],
 'sixFourteen':[4,4,-1,0],'quartic':[4]*4,'seven113':[4,4,-3,0],'seven122':[4,-1,-1,0],
 'pureWeight':[6,2,0,0],'backgroundSplit':[1,2,2]}
good=[]; bad=[]; neg=[]
for name,frm,to in table('changes',19):
    s=re.search('^theorem '+name+r' (.*? := by omega)$',src,re.S|re.M)[1]
    check(s.count(frm)==1,name)
    v=s.replace(frm,to)
    print(name,frm,'=>',to,wits[name])
    good.append('example '+' '.join(s.split()))
    bad.append('example '+' '.join(v.split()))
    bind,goal=' '.join(v.split()).split(') : ',1)
    parts=re.findall(r'\(([^:]+): (.*?)\)(?=\s+\(|$)',bind+')')
    keys=parts[0][0].split()
    check(len(wits[name])==len(keys),name)
    formula=' → '.join(['('+p+')' for _,p in parts[1:]]+['('+goal.split(' := by')[0]+')'])
    for k,i in zip(keys,wits[name]):
        formula=re.sub(r'\b'+k+r'\b',f'({i} : {parts[0][1]})',formula)
    neg.append('example : ¬ ('+' '.join(formula.split())+') := by decide')
run(make('Retained',good+neg))
negative('ChangedProofs',bad,'omega could not prove the goal')
print('PASS 61 named theorems, standard axioms only, 22 controls and negations, 19 controls and concrete counterexamples, 41 expected rejections')
