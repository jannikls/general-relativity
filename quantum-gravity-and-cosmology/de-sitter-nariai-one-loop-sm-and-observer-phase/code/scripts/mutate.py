"""Fresh statement mutations. Keep the original proof text in each control and mutant."""
from pathlib import Path
import subprocess as sp, re, json
cert=Path('Certificate.lean').read_text()
names=re.findall(r'^theorem (\w+) ',cert,re.M)
if len(set(names))!=128 or len(names)!=128: raise ValueError(names)
deps={}
for line in Path('deps.log').read_text().splitlines():
    m=re.fullmatch(r"'Nariai\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[(.*?)\])",line)
    if not m: raise ValueError(line)
    deps[m[1]]=set(m[2].split(', ')) if m[2] else set()
if set(deps)!=set(names): raise ValueError('incomplete axioms')
axioms=set.union(*deps.values())
if axioms-{'Classical.choice','Quot.sound','propext'}: raise ValueError(axioms)
print('Independent dependency check',len(deps),sorted(axioms))
changes="""negativeCost|x^2/w < 0|x^2/w > 0
blockBare|= K|= -K
downToCount|= 1|= -1
countProduct|= 1|= -1
turns|2*D+1|2*D+2
emptySphere|= -1|= 1
emptyFour|= -1|= 1
changeSign|= 1|= -1
scalarQuartet|4*n|4*n+1
jacobiKernel|k = -1|k = -2
flatKernel|↔ k = 0|↔ k = 2
brokenSphere|4*(D-1)|4*(D+1)
lineConstant|2/(s*p)|3/(s*p)
reflectEv|= ev n l|= ev n l + 1
low|l+n ≤ 1|l+n ≤ 0
exchange|n=0|n=1
noTTKernel|tt l n = 0|tt l n = 1
netLow|-17|-18
spinShift|x-4+2|x-4+1
traceGap|4 <|6 <
sphereTT|0 < k|0 > k
productScalar|2 <|5 <
exceptionalEigen|iso 0 1 = 1|iso 0 1 = 0
gaugeObstruction|↔ a=0|↔ a=1
traceHessian|= -2*g|= -4*g
ringFraction|2/(l-2)|3/(l-2)
ringLimit|=2/3|=1/3
ringNorm|a/(2*(a-2))|a/(3*(a-2))
ringPositive|0 < ev|0 > ev
homogeneousFour|x=0|x=1
massEnd|1) ≤ 3|1) ≤ 2
scaledHorizon|3-z*q|3+z*q
lengthSquared|16*p|15*p
pFactor|0 < 2/p|0 > 2/p
rFactor|< (r+1)|> (r+1)
centerRoot|q=1|q=2
centerJacobian|=12|=13
shellMassDerivative|) 2 0|) 1 0
realAxis|0 < 2|0 > 2
cosmological|< 0|> 0
gravLog|473/45|474/45
maxLog|-7/45|7/45
fermLog|13/180|13/90
higgsLog|1/30|1/60
pOne|2597/360|2598/360
withProbe|601/90|600/90
absoluteG|-839/120|-838/120
zGrav|541/60|540/60
zPhoton|59/45|58/45
zDirac|11/90|12/90
zScalar|1/120|1/60
volume|3/4|3/5
linearLocal|3*a|4*a
invariantUnique|-9*a|-8*a
anomalyCancel|=0|=1
noSphere|-2*n|-3*n
orbifold|2/8|3/8
gravCP|18*u|17*u
vectorCP|9*u/2|8*u/2
anomalyCubic|-2/3|-1/3
anomalyLinear|= -1|= 1
qstrong|+2)|+5)
qbounds|+1)|+6)
step0|term 0 x|term 1 x
step1|term 2 x|term 3 x
bound0|≤ 3|≤ 1
bound1|≤ 3|≤ 1"""
old={l.split('|')[0] for l in Path('cases').read_text().splitlines()}
for mutate in (False,True):
    out='import Certificate\nnamespace Nariai\nopen Complex Filter\nnoncomputable section\nset_option maxHeartbeats 800000\n'
    ranges={}
    for case in changes.splitlines():
        name,a,b=case.split('|')
        if name in old or name in ranges: raise ValueError(name)
        src=re.search(r'^theorem '+name+r' .*?(?=\n\S)',cert,re.S|re.M)[0]
        before,proof=src.split(':=',1)
        if a not in before: raise ValueError(case)
        start=out.count('\n')+1
        stmt=before.replace(a,b,1) if mutate else before
        out+=stmt.replace('theorem '+name,'theorem independent_'+name,1)+':='+proof+'\n'
        ranges[name]=(start,out.count('\n'))
    file='Negative.lean' if mutate else 'Unchanged.lean'
    Path(file).write_text(out)
    proc=sp.run(['lean','-j3','--json',file],text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
    errors=set()
    for line in proc.stdout.splitlines():
        msg=json.loads(line)
        if msg['severity']!='error': continue
        row=msg['pos']['line']
        name=next(k for k,(i,j) in ranges.items() if i<=row<=j)
        print(file,name,row,msg['data'])
        if re.search('unknown (identifier|constant|module)|unexpected|heartbeat|failed to synthesize|timeout|panic|recursion depth|invalid field',msg['data'],re.I): raise ValueError(line)
        errors.add(name)
    if proc.returncode!=int(mutate) or errors!=(set(ranges) if mutate else set()): raise ValueError((proc.returncode,set(ranges)-errors))
    print('PASS',file,len(ranges),'proofs',len(errors),'distinct rejections')
