from pathlib import Path
import re, subprocess as sp, json, hashlib, sys, os
os.chdir(Path(__file__).resolve().parent)
files=['Certificate.lean','lean-toolchain','check.py']
source=Path(files[0]).read_text()
names=re.findall(r'^theorem (\w+)',source,re.M)
mut=[
 ('deletionStep','‖z₀‖ ≤','‖z₀‖ <'),
 ('attenuation','≤ 1/3','≤ 1/4'),
 ('areaOrDistance','‖f 1‖ * r^d','‖f 1‖ * r^(d+1)'),
 ('transfer','x ≤ 1 / r','x < 1 / r'),
 ('scale3','98/100','102/100'),
 ('haarSlack','3^(k-1)','4^(k-1)'),
 ('expUpper','5/96','2/96'),
 ('closeTwo','20079/100000','20070/100000'),
 ('closeThree','102/100','101/100'),
 ('besselRatio','199495/1000000','199480/1000000'),
 ('softCost','103/100000','101/100000'),
 ('twoLoads','591/100000','590/100000'),
 ('threeLoads','1806/100000','1805/100000'),
 ('visitBound','69/100','65/100'),
 ('stepContraction','994467/1000000','999999/1000000'),
 ('pathContraction','r^n * v i','r^(n+1) * v i'),
 ('packetRepair','/(1-2*S)','/(1-3*S)'),
 ('slotUpdate','+r+y','+r+2*y'),
 ('pairBudget','(2*q+1)','(2*q+2)'),
 ('retainedFlags','max (s-1) n','min (s-1) n'),
 ('pinchedRow','t i j * f j ≤ C) :','t i j * f j ≤ C+1) :'),
 ('clusterConsequences','x ≤ Real.exp','x < Real.exp'),
 ('finiteTension','(10000+c)','(9999+c)')]
mut += [
 ('fundamentalTriality','ch 1 0 + ch 1 0 ≠ 0','ch 1 0 + ch 1 0 = 0'),
 ('noFixedTensor','(hw : w^2 ≠ 1)','(hw : w^2 = 1)'),
 ('schurSlots','schur (1,0) (1,0) = 0','schur (1,0) (1,0) = 1'),
 ('varianceMoment','0 ≤ E*Z-D^2','0 < E*Z-D^2'),
 ('varianceMonotone','0 ≤ E b*Z b-(D b)^2','0 ≥ E b*Z b-(D b)^2'),
 ('endpointScale','81/1000','1081/1000'),
 ('factorialStep','2/(k+2:ℝ)','2/(k+3:ℝ)'),
 ('jointRepair','s*2*s*m/(1-2*s)','s*3*s*m/(1-2*s)'),
 ('lossBound','a ≤ K','a < K'),
 ('asymptoticArea','-s*(A n : ℝ)','-s*(A n : ℝ)-1'),
 ('gapRate','Real.log r ≤','Real.log r <'),
 ('threeBudget','25518/1000000','25517/1000000'),
 ('closeThreeEndpoint','1026/1000','1025/1000')]
mut += [("packetBudgetEndpoint","837/1000000","836/1000000"),("closeTwoEndpoint","20128/100000","20125/100000"),("memoryWindow","2083/10000","2000/10000")]
mut += [("besselEndpoint","200225/1000000","200224/1000000"),
        ("computedPacket","436/100000","435/100000")]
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
    def lean(s):
        return sp.run(['lean','-j2','--stdin'],text=True,input=s,stdout=sp.PIPE,stderr=sp.STDOUT)
    receipt={'files':versions(),'version':sp.check_output(['lean','--version'],text=True).strip(),'mut':[]}
    p=lean(source+'\n'+'\n'.join('#print axioms YM.'+t for t in names))
    assert p.returncode==0,p.stdout
    receipt['axioms']=p.stdout.splitlines()
    print(receipt["axioms"],file=sys.stderr,flush=True)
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
