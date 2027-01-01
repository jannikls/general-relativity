"""Use in a prepared Mathlib project. Pass the absolute path to Mirror.lean."""
if not __debug__: raise SystemExit("run without -O")
from pathlib import Path
import hashlib,subprocess,sys,tempfile,re
src=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(src).hexdigest()=="43827a008e21212307f71d31a491345e30c382c49b19713a65925981e0b77b11"
s=src.decode()
changes=[
 ("balance", "↔ E = A*r", "↔ E = A*r+1"),
 ("mirror","A = s*A₀ ∧","A = A₀ ∧"),
 ("dilute","(46:ℝ)","(47:ℝ)"),
 ("oneZero","exp (-1) := by","exp (-2) := by"),
 ("photon","= G/(N*L) :=","= s*G/(N*L) :="),
 ("fluence","= R/P :=","= s*R/P :="),
 ("commonBath","s*s*n-s*r","s*s*n-2*s*r"),
 ("mixture","t ≤ max","t+1 ≤ max"),
 ("share","≤ c := by","≤ c-1 := by"),
 ("witness"," < -46 := by"," < -47 := by"),
 ("conditional","= a/(a+b) := by","= b/(a+b) := by"),
 ("mirror","A-e*E =","A+e*E ="),
 ("cap","≤ L*N/G","≤ L*N/(2*G)")]
def run(p,txt):
    p.write_text(txt)
    return subprocess.run(["lake","env","lean","-DwarningAsError=true",str(p)],
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
if __name__=="__main__":
    with tempfile.TemporaryDirectory(dir=".") as d:
        p=Path(d)/"Mirror.lean"
        base=run(p,s)
        print(base.stdout)
        assert base.returncode==0 and base.stdout.count("depends on axioms: [propext, Classical.choice, Quot.sound]")==15
        for name,old,new in changes:
            start=s.index("theorem "+name+" ")
            end=s.find("\n\n",start)
            assert s[start:end].count(old)>=1
            r=run(p,s[:start]+s[start:end].replace(old,new,1)+s[end:])
            n=s[:start].count("\n")+1
            m=s[:end].count("\n")+1
            print(name,new,r.stdout)
            assert r.returncode!=0 and any(n<=int(i)<=m for i in re.findall(r"Mirror\.lean:(\d+):\d+: error:",r.stdout))
