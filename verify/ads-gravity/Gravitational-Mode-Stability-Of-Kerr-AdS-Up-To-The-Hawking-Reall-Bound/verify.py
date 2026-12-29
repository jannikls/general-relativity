if not __debug__: raise SystemExit("Unoptimized Python required")
from pathlib import Path
from hashlib import sha256
import os,sys,re
root=Path(__file__).resolve().parent
def check(ok,why):
    if not ok: raise ValueError(why)
def payload():
    files=["certify.cpp","derive.py","seeds.txt","coefficients.txt","include/grproof/arb_core.hpp","worker.py","stationary.py"]
    files+=sorted(str(p.relative_to(root)) for p in (root/"algebra").glob("*.py"))
    check(len(files)==15,"remote inputs")
    return {f:(root/f).read_bytes() for f in files}
def payload_hash(data):
    return sha256(b"".join(n.encode()+b"\x00"+sha256(data[n]).digest() for n in sorted(data))).hexdigest()

def digest(b):
    return sha256(b).hexdigest()

def validate():
    import contextlib, io
    from fractions import Fraction as Q
    from collections import defaultdict
    from audit import audit
    from majorants import audit as majorants
    audit()
    with contextlib.redirect_stdout(io.StringIO()) as out:
        majorants(root)
    check(out.getvalue()==Path("ratios.txt").read_text(),"rational inequalities")
    print("60 independent rational inequalities on the full half-line")
    raw=Path("symbolic.log").read_bytes()
    light=Path("light.txt").read_bytes()
    full=Path("certificate.txt").read_bytes()
    log=Path("replay.log").read_text()
    check(log.startswith("personal jannik-21093 verified\ninputs "+payload_hash(payload())+"\napp ap-"),"remote input digest")
    check("symbolic "+digest(raw) in log and "light "+digest(light) in log,"derivations and light")
    check(log.endswith(f"PASS 256 release and sanitizer jobs {len(full)} {digest(full)}\n"),"joined certificate")
    check(Path("stationary.txt").read_text() in log and "compact 0.285623052  second equation 0.285623052" in log,"stationary illustration")
    check(raw.endswith(b"Polar oscillator, radial oscillator, action, regularization and Liouville identity OK\n")
          and b"Exact generated coefficient stream 341 rows 7408 bytes" in raw
          and b"exact Dirichlet / Robin factorization" in raw,"algebra record")
    check(light.splitlines()[0]==b"U terms=328 inequalities=60 N=2^80 gamma=1024","bound inventory")
    print("Remote payload and full certificate digests match",digest(full))
    print("Symbolic record matches the remote run",digest(raw))
    seeds=Path("seeds.txt").read_text().splitlines()
    check(len(seeds)==36,"seed inventory")
    def bounds(token,places):
        match=re.fullmatch(r"\[(-?\d+),(-?\d+)\]e-(\d+)",token)
        check(match,"ball format")
        lo,hi,p=map(int,match.groups())
        check(p==places and lo<hi,"interval")
        return lo,hi
    by_job=defaultdict(list)
    records={tag:{} for tag in "UQGAW"}
    counts=dict(U=1,Q=36,G=4096,A=1091,W=24576)
    damping=defaultdict(list)
    for line in full.splitlines(keepends=True):
        v=line.decode("ascii").split()
        tag=v[0]
        check(tag in records,"unknown record")
        i=0 if tag=="U" else int(v[1])
        check(i in range(counts[tag]) and i not in records[tag],"index")
        by_job[i%256].append(line)
        if tag=="U":
            check(line==light.splitlines(keepends=True)[0],"bounds")
            item=line
        elif tag=="W":
            n,dd,rr=map(int,v[2:])
            check(n==1 and max(abs(dd),abs(rr))<=n,"crossings")
            item=(dd,rr)
        elif tag=="G":
            check(len(v)==3,"tile format")
            item=bounds(v[2],9)
            check(item[0]>0,"tile loses action")
        elif tag=="A":
            check(len(v)==4 and 0<int(v[2])<1024,"quadrature panels")
            item=bounds(v[3],40)
            check(item[0]>0 and item[1]-item[0]==1,"point width")
        else:
            k,m,r,a,*values=seeds[i].split()
            check([k,m,a]==v[2:5] and r==".2" and len(v)==9 and len(values)==4,"seed labels")
            check(int(k)==2*(i//2%2)-1 and int(m)==32+4*(i//4)
                  and a==(".04" if i%2 else ".02"),"root grid")
            for j,(s,z,p) in enumerate(zip(v[5:],values,[48,190,48,190])):
                lo,hi=bounds(s,p)
                check(hi-lo<=2,"outward rounding")
                x=Q(z)*(-1 if j==1 else 1)
                check(Q(lo,10**p)<=x-Q(1,10**193) and Q(hi,10**p)>=x+Q(1,10**193),"center or radius")
                if j==1:
                    check(lo>10**40*(hi-lo),"damping precision")
                    damping[k,a].append((int(m),lo,hi))
            item=v
        records[tag][i]=item
    for tag,n in counts.items():
        check(len(records[tag])==n,"incomplete "+tag)
    check(b"".join(row for j in range(256) for row in by_job[j])==full,"job ordering")
    all_lines=set(full.splitlines())
    check(len(light.splitlines())==4 and all(s in all_lines for s in light.splitlines()),"light witnesses")
    workers=set()
    for i in range(32):
        sha=digest(b"".join(row for j in range(i,256,32) for row in by_job[j]))
        m=re.search(rf"(?m)^shard {i} (ta-\S+) {sha} O2=san x86_64 .+libflint-dev.+$",log)
        check(m,"worker/digest")
        workers.add(m[1])
    check(len(workers)==32,"unique worker count")
    print("All 256 jobs match 32 distinct personal Modal workers ")
    G,A,W=records["G"],records["A"],records["W"]
    for i in range(33):
        for j in range(33):
            point=A[2+i*33+j]
            for h in (2*i-1,2*i):
                for k in (2*j-1,2*j):
                    if h in range(64) and k in range(64):
                        l,r=G[64*h+k]
                        check(l*10**31<=point[0] and point[1]<=r*10**31,"point outside touching tile")
    print("4096 geometry tiles, 131072 radial intervals, 1091 action values")
    print("Action range enclosed in",min(v[0] for v in G.values()),max(v[1] for v in G.values()),"times 10^-9")
    for i in [0,1]:
        print("R=1/5 action",i,A[i],"times 10^-40")
    crossings={i:v for i,v in W.items() if any(v)}
    check(crossings=={3096:(0,-1),22674:(0,1)},"oriented edges")
    winding=tuple(sum(col) for col in zip(*W.values()))
    check(winding==(0,0),"winding")
    print("24576 shared edges without unresolved leaves. D and Robin winding",winding)
    # Exact multiplicities at the base after analytic reduction.
    limit=1<<80
    check((limit-1)*limit-1<limit**2<limit*(limit+1)-1,"last angular label")
    # m=0, +/-1 and +/-2 each have W-2 labels. For 3<=|m|<W there are W-|m|.
    labels=5*(limit-2)+(limit-3)*(limit-2)
    check(labels==limit**2-4 and labels*sum(winding)==0,"base count")
    print("Signed (ell,m) pairs after analytic reduction",labels,"total radial count",labels*sum(winding))
    for key,points in sorted(damping.items()):
        p=sorted(points)
        check([t[0] for t in p]==list(range(32,65,4)),"root labels")
        check(all(b[2]<a[1] for a,b in zip(p,p[1:])),"sample damping")
        print("Branch, a",key,"9 isolated roots, m=64 damping",p[-1][1:],"times 10^-190")
    check(len(full.splitlines())==sum(counts.values()),"record count")
    return records

def inventory():
    names=sorted(p for p in root.rglob("*") if p.is_file() and p!=root/"SHA256SUMS")
    check(not any(p.is_symlink() for p in root.rglob("*")),"symlink")
    return "".join(f"{digest(p.read_bytes())}  {p.relative_to(root).as_posix()}\n" for p in names)

def refusal_tests():
    import subprocess
    files=sorted(root.rglob("*.py"))
    for flag in ["-O","-OO"]:
        for p in files:
            r=subprocess.run([sys.executable,"-I","-B",flag,str(p)],capture_output=True,timeout=60)
            check(r.returncode==1 and not r.stdout and r.stderr==b"Unoptimized Python required\n",f"refusal {p.name} {flag}")
        print(f"PASS {flag} refused by all {len(files)} Python files")

if __name__=="__main__":
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(root))
    os.chdir(root)
    check(not sys.argv[1:],"no arguments expected")
    check(Path("SHA256SUMS").read_text()==inventory(),"code inventory mismatch")
    print("PASS complete code inventory")
    validate()
    refusal_tests()
    print("PASS offline verification of recorded arithmetic and replay hashes")
