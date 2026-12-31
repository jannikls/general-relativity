"""Offline replay. Use --generate only when every deliverable is final."""
import sys
sys.dont_write_bytecode=True
import csv, hashlib, os, re, subprocess
from fractions import Fraction
from pathlib import Path
from xml.etree import ElementTree
__author__ = "Jannik Schilling"
base=Path(__file__).resolve().parent
os.chdir(base)
lib=base
build=base/".build"
os.environ.update(TMPDIR=str(build),CLANG_MODULE_CACHE_PATH=str(build/"clang"),
                  PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1")
def require(value,name):
    if not value:
        raise ValueError(name)
def manifest(generate=False):
    paths=sorted(p for p in base.rglob("*") if p.is_file() and not set(p.relative_to(base).parts) & {".build","__pycache__","SHA256SUMS"})
    inventory=b"".join((hashlib.sha256(p.read_bytes()).hexdigest()+"  "+p.relative_to(base).as_posix()+"\n").encode() for p in paths)
    target=Path("SHA256SUMS")
    if generate:
        require(not target.exists() and not target.is_symlink(),"existing manifest")
        with target.open("xb") as file:
            file.write(inventory)
    require(target.read_bytes()==inventory,"manifest")
    print("PASS SHA256SUMS",len(inventory.splitlines()),"files")
def interval(t):
    m=re.fullmatch(r"\[(-?\d+),(-?\d+)\]e-(\d+)",t)
    a,b,p=map(int,m.groups())
    require(a<=b,"interval ordering")
    return Fraction(a,10**p),Fraction(b,10**p)
def tables():
    rows=[line.split() for line in Path("certificates.txt").read_text().splitlines()]
    expected={("grid",str(i),str(s)) for i in range(6) for s in (1,3,6,10,16,24,30)}
    expected.update(("match",str(i),s) for i in range(1,6) for s in ("1000","100000"))
    expected.add(("limit","0","B"))
    require(len(rows)==len(expected) and {tuple(r[:3]) for r in rows}==expected,"table coverage")
    for row in rows:
        require(len(row)==(11 if row[0]=="match" else 8),"row shape")
        c,k,i,l,q=map(interval,row[-5:])
        for lo,hi in [c,k,i,l,q]:
            require(0<lo and hi-lo<=Fraction(2,10**42),"interval width")
        require(2*k[0]<=3*l[1]*c[1]**5 and 2*k[1]>=3*l[0]*c[0]**5,"tidal identity")
        if row[0]=="grid" and row[1]=="0":
            p=Fraction(int(row[2]),100)
            exact=(1-((1+p)/(1+3*p))**2)/2
            require(c[0]<=exact<=c[1],"uniform C")
    for target in [1000,100000]:
        lines=[row for row in rows if row[:1]==["match"] and int(row[2])==target]
        require([int(row[1]) for row in lines]==list(range(1,6)),"matched indices")
        for t in lines:
            p,u,v=map(interval,t[3:6])
            n=Fraction(int(t[1]),2)
            require(p[0]>0 and p[1]*(1+1/n)<1 and u[0]>0>v[1],"causal brackets")
            lo,hi=interval(t[-2])
            require(lo<=target<=hi,"fixed Lambda")
        for j,name in [(-3,"I"),(-1,"Q")]:
            column=[interval(t[j]) for t in lines]
            if j==-3:
                column.reverse()
            require(all(x[1]<y[0] for x,y in zip(column,column[1:])),"strict order")
            low,high=column[0],column[-1]
            lower=100*(high[0]/low[1]-1)
            upper=100*(high[1]/low[0]-1)
            scale=10**39
            print("Lambda",target,name,"spread percent",f"[{lower*scale//1},{-(-upper*scale//1)}]e-39")
    print("PASS intervals, matched orders, uniform-density compactness")
def replay():
    build.mkdir(exist_ok=True)
    prefix=Path(os.environ.get("FLINT_PREFIX","/opt/homebrew" if sys.platform=="darwin" else "/usr"))
    flags=[os.environ.get("CXX","clang++"),"-std=c++20","-pthread","-Wall","-Wextra","-Werror",
           "-I"+str(lib/"include")]
    # Keep Clang include_next search order for the standard system headers.
    if prefix.resolve()!=Path("/usr"):
        flags+=["-isystem",str(prefix/"include"),"-L"+str(prefix/"lib")]
    log=Path("shards.txt").read_text().splitlines()
    name=Path("tov_iloveq_cert.cpp")
    require(len(log)==17 and log[0]=="source "+hashlib.sha256(name.read_bytes()).hexdigest(),"source digest")
    for label,opts in [("release",["-O2"]),("sanitize",["-O1","-fsanitize=address,undefined",
                "-ftrapv","-fno-sanitize-recover=all","-fno-omit-frame-pointer"])]:
        exe=build/label
        subprocess.run(flags+opts+[str(name),"-o",str(exe),"-lflint","-lgmp","-lmpfr"],check=True)
        def run(i):
            return subprocess.check_output([exe,str(i)])
        chunks=list(map(run,range(16)))
        require(b"".join(chunks)==Path("certificates.txt").read_bytes(),label)
        for i,data in enumerate(chunks):
            digest=hashlib.sha256(data).hexdigest()
            require(log[i+1]==f"{i:02} {len(data)} {digest}",digest)
        print("SHA256",hashlib.sha256(b"".join(chunks)).hexdigest())
        print("PASS",label,*opts,"16 shards against archive and recorded digests",flush=True)
def exploratory():
    raw=subprocess.check_output([sys.executable,"trajectories.py"],text=True)
    records=list(csv.DictReader(raw.splitlines()))
    archived=list(csv.DictReader(Path("modes.csv").read_text().splitlines()))
    require(len(records)==len(archived)==10,"mode records")
    print("Maximum shooting change in this replay",max(float(x["max_change"]) for x in records))
    for x,y in zip(records,archived):
        for k in x:
            require(abs(float(x[k])-float(y[k]))<(1e-5 if k=="max_change" else 1e-7),"shooting "+k)
    for i,baseval in [(6,.6935381901606984),(9,.12654109327249654)]:
        r=records[i]
        require(abs((float(r["cow_R"])/float(r["R"]))**2-baseval)<2e-9,"stellar")
    print("PASS numerical replay of ten shooting diagnostics and two stellar Cowling comparisons")
    from figures import render
    for name,data in render().items():
        require(Path(name).read_text()==data,name)
        ElementTree.fromstring(data)
    print("PASS SVG replay")
if __name__=="__main__":
    args=sys.argv[1:]
    if not __debug__: raise SystemExit("Assertions required")
    if args==["--static"]: tables(); replay(); sys.exit(0)
    if args==["--generate"]:
        manifest(True)
    elif args==["--manifest"]:
        manifest()
    else:
        require(args in ([],["--science"]),"arguments")
        if not args:manifest()
        tables()
        replay()
        subprocess.run([sys.executable,"tov_coupled_raw.py"],check=True)
        exploratory()
        subprocess.run([sys.executable,"endpoint.py"],check=True)
        print("PASS offline replay")
