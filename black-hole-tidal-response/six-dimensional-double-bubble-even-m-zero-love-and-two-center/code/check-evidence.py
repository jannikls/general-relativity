"""Read the declaration, negative-test and interval reports without floating point."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as Q
import re, subprocess
def read(name):return Path(name).read_text()
def balls(s):
    out=[]
    for a,b in re.findall(r'\[(-?[\d.e+-]+) \+/- ([\d.e+-]+)\]',s):
        v,r=Q(a),Q(b)
        assert r>=0
        out.append((v-r,v+r))
    return out
assert "version 4.37.1," in read("results/version.log")
subprocess.run(["sh","scripts/check_lean.sh"],cwd="boundary",check=True)
for mod,count in zip("Cls Compact Elliptic Obstruction Audit Reference".split(),(19,38,32,27,105,38)):
    root="sectors" if mod in ("Audit","Reference") else "boundary"
    src=read(f"{root}/lean/{mod}.lean")
    log=read(root+"/logs/"+(mod.lower()+".log" if root=="sectors" else mod+".audit"))
    assert not re.search(r"\b(sorry|axiom|admit|native_decide|unsafe)\b",src)
    ns=re.search("^namespace (.*)",src,re.M)[1]
    ids=[ns+"."+name for name in re.findall(r"^theorem (\w+)",src,re.M)]
    deps=re.findall(r"^'([^']+)' depends on axioms: \[(.*?)\]$",log,re.M)
    assert "error:" not in log and "sorryAx" not in log
    assert len(set(ids))==len(ids)==log.count("depends on axioms:")==count
    assert sorted(ids)==sorted(name for name,ax in deps)
    assert all(set(ax.split(", "))<={"Classical.choice","Quot.sound","propext"} for _,ax in deps)
    print(mod,count,"standard axiom reports")
for f,g,k in [("sectors/lean/Break.lean","sectors/logs/break.log",50),("independent/Negative.lean","results/negative.log",4)]:
    lines=[i+(1 if k==50 else 0) for i,l in enumerate(read(f).splitlines(),1) if l.startswith("theorem ")]
    errors=[int(v) for v in re.findall(r"\.lean:(\d+):\d+: error: unsolved goals",read(g))]
    assert errors==lines and len(lines)==k==read(g).count("error:")
print("259 declarations and 38 + 50 + 4 proof rejections")
jobs=[(root,str(p.relative_to(root))) for root in ("boundary","sectors") for p in Path(root,"scripts").rglob("*.py")]
rows=read("results/status.log").splitlines()
assert len(jobs)==38 and len(rows)==114
for mode in ("NONE","-O","-OO"):
    for root,path in jobs:
        assert f"{root} {mode} {path} {int(mode!='NONE')}" in rows
print("38 normal, 76 guarded")
target=Q("-0.0526293269847778725488752938077275736496")
for site in ("alpha","beta","gamma"):
    weak=read(f"results/weak_{site}.log").splitlines()
    assert [s.split()[:4] for s in weak]==[[v,"40","21","420"] for v in ["512","256"]]
    for s in weak:
        gap,lo,hi=balls(s)
        assert 0<gap[0]<=gap[1]<Q("1.748e-48")
        assert Q("-0.052629326984777872548875293807727573649551737774")<lo[0]<hi[1]<Q("-0.052629326984777872548875293807727573649551737771")
        assert max(abs(hi[1]-target),abs(lo[0]-target))<Q("5e-41")
        assert lo[0]+gap[0]<=hi[1] and lo[1]+gap[1]>=hi[0]
print("6 weak projections, gap and rounding cells")
for bits in (256,512):
    log=read(f"results/three-{bits}.log").splitlines()
    idx=re.findall(r"^(\d+) \(",read(f"results/regions-{bits}.log"),re.M)
    assert sorted(map(int,idx))==list(range(134))
    for line,L,H in zip(log[-2:],("0.001476811417579","0.004547898840921"),("0.001476816709925","0.004547908572799")):
        lo,gap,hi=balls(line)
        assert gap[0]>0 and Q(L)<lo[0]<hi[1]<Q(H)
    print(bits,"134 charts and two strict inclusions")
odd=read("results/crossing.log").splitlines()
assert balls(odd[0].split("K22")[1])[0][0]>0>balls(odd[1].split("K22")[1])[0][1]
lo,hi=balls(odd[-1].split("K21")[1])[0]
assert Q(".005")<lo<hi<Q(".006")
for j in range(2):
    rows=read(f"sectors/logs/ranks_{j}.log")
    assert rows.count("AZ=0 free diagonal positive lead rank 2")==9
assert "151/151 independent symbolic substitution" in read("results/bipolar.log")
assert "symbolic rank 31" in read("results/execution/sectors_two.py.log")
print("odd interval, 18 leading ranks and 151 residuals")
for folder,script in [("boundary","compare"),("sectors","cross")]:
    subprocess.run(["python",f"scripts/{script}.py"],cwd=folder,check=True)

