from pathlib import Path
import re, subprocess as sp, json, hashlib, sys, os
os.chdir(Path(__file__).resolve().parent)
files=['Certificate.lean','lean-toolchain','check.py']
source=Path(files[0]).read_text()
names=re.findall(r'^theorem (\w+)',source,re.M)
mut=[
 ('areaOrDistance','‖f 1‖ * r^d','‖f 1‖ * r^(d+1)'),
 ('transfer','x ≤ 1 / r','x < 1 / r'),
 ('expUpper','5/96','2/96'),
 ('pathContraction','r^n * v i','r^(n+1) * v i'),
 ('pinchedRow','t i j * f j ≤ C) :','t i j * f j ≤ C+1) :'),
 ('clusterConsequences','x ≤ Real.exp','x < Real.exp'),
 ('fusion','(2,0)','(0,0)'),
 ('noSinglet','2 ≤','1 ≤'),
 ('triality','q+1','q+2'),
 ('chargeLoss','a + h ≤ 3','a + h ≤ 2'),
 ('queueBudget','82/1000','72/1000'),
 ('repairSeries','1 - S','1 + S'),
 ('overlap','218/300','218/400'),
 ('schur','q^2 *','q^3 *'),
 ('martingale','‖K x‖ ≤','‖K x‖ <'),
 ('slabMass','2*k','1*k'),
 ('physical','/ 8','/ 7'),
 ('repairIteration','B / (1-S)','B / (1+S)'),
 ('packetBudget','17614/1000000','19000/1000000'),
 ('closeTwo','329/1000','328/1000'),
 ('closeThree','1055/1000','1053/1000'),
 ('softCost','451/100000','449/100000'),
 ('highRow','2 * tail','1 * tail'),
 ('finiteWave','cost n x ≤','cost n x <'),
 ('repairCharge','3105/100000','3200/100000'),
 ('schurMass','2*k','1*k')]
def sha(data):return hashlib.sha256(data).hexdigest()
def versions():return {f:sha(Path(f).read_bytes()) for f in files}
def changes():
    for name,x,y in mut:
        b=source.index('theorem '+name+' ')
        e=source.index(':= by',b)
        assert source[b:e].count(x)==1
        z=source[:b]+source[b:e].replace(x,y)+source[e:]
        yield name,z,source[:b].count('\n')+1,source[:source.find('\n\n',e)].count('\n')+1
def run():
    assert __debug__ and len(names)==26
    def lean(s):
        return sp.run(['lean','-j2','--stdin'],text=True,input=s,stdout=sp.PIPE,stderr=sp.STDOUT)
    receipt={'files':versions(),'version':sp.check_output(['lean','--version'],text=True).strip(),'mut':[]}
    p=lean(source+'\n'+'\n'.join('#print axioms YM.'+t for t in names))
    assert p.returncode==0,p.stdout
    receipt['axioms']=p.stdout.splitlines()
    print(receipt["axioms"],file=sys.stderr,flush=True)
    list(changes())
    for name,s,lo,hi in changes():
        print('mutating',name,file=sys.stderr,flush=True)
        p=lean(s)
        receipt['mut'].append([name,sha(s.encode()),p.returncode,p.stdout])
        assert p.returncode==1,(name,p.stdout)
    verify(receipt)
    return receipt
def verify(r):
    assert __debug__ and r['files']==versions() and '4.37.1' in r['version']
    assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|partial)\b',source)
    assert len(r['axioms'])==len(names)==len(r['mut'])==len(mut)
    for t,l in zip(names,r['axioms']):
        m=re.fullmatch("'YM."+t+"' depends on axioms: \\[(.*)\\]",l)
        assert (m and set(m[1].split(', '))<={'Classical.choice','Quot.sound','propext'}) or l=="'YM."+t+"' does not depend on any axioms",l
    for (name,s,lo,hi),(n,d,code,out) in zip(changes(),r['mut']):
        assert n==name and code==1 and d==sha(s.encode())
        errors=re.findall(r'^<stdin>:(\d+):\d+: error',out,re.M)
        assert errors and lo<=int(errors[0])<=hi,(n,out)
if __name__=='__main__':
    if '--run' in sys.argv:
        print(json.dumps(run(),indent=2));sys.exit()
    verify(json.loads(Path('receipt.json').read_text()))
    print('Lean receipt checked',len(names),'theorems',len(mut),'mutations')
