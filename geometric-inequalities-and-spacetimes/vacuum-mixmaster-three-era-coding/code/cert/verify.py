#!/usr/bin/env python3
"""Rational checks on directed decimal enclosures with paired build receipts."""
from fractions import Fraction as Q
import hashlib
from math import isqrt
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
LIB = HERE
TRACE = HERE / "ledger.json"
RECEIPTS = HERE / "runs.json"
LEVELS = [256, 512]
COMPILER = {"linux-gcc": "g++", "linux-clang": "clang++", "darwin-clang":"clang++"}
BASE = ["-std=c++20", "-pthread", "-Wall", "-Wextra", "-Werror", "-Iinclude"]
MODES = {"release": ["-O2", "-DNDEBUG"],
         "checked": ["-O1", "-fno-omit-frame-pointer", "-fsanitize=address,undefined",
                     "-fno-sanitize-recover=all", "-ftrapv", "-no-pie"]}
LINK = ["ix.cpp", "-lflint", "-lmpfr", "-lgmpxx", "-lgmp"]
ENV = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
       "GRPROOF_LOCAL_MAX_THREADS": "2",
       "ASAN_OPTIONS": "detect_leaks=1:halt_on_error=1",
       "UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1"}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def strict_load(raw):
    def invalid(_):
        raise ValueError("noninteger literal")

    def pairs(items):
        d = dict(items)
        check(len(d) == len(items), "duplicate key")
        return d
    return json.loads(raw, object_pairs_hook=pairs, parse_float=invalid, parse_constant=invalid)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def snapshot():
    return {"ix.cpp": (HERE / "ix.cpp").read_text(),
            **{name: (LIB / name).read_text() for name in
               ["include/grproof/arb_core.hpp", "include/grproof/v5/validated_kernel.hpp",
                "include/grproof/v5/assumption_ledger.hpp"]}}


def commands(host):
    extra = ["-isystem","/opt/homebrew/include","-L/opt/homebrew/lib"] if host=="darwin-clang" else []
    return {mode: [COMPILER[host], *BASE, *extra,
                   *(flag for flag in flags if host!="darwin-clang" or flag!="-no-pie"),
                   *LINK,"-o",mode] for mode,flags in MODES.items()}

def environment(h):
    env=dict(ENV,VECLIB_MAXIMUM_THREADS="1",MKL_NUM_THREADS="1")
    if h=="darwin-clang":
        env["ASAN_OPTIONS"]="detect_leaks=0:halt_on_error=1"
    return env

def worker():
    import sys, platform, tempfile, os, json, subprocess, hashlib
    from pathlib import Path
    job=json.load(sys.stdin)
    os.umask(0o077)
    os.environ.update(job["env"])
    with tempfile.TemporaryDirectory(dir="/tmp",prefix="ix-") as work:
        os.environ["TMPDIR"]=work
        os.environ["CLANG_MODULE_CACHE_PATH"]=work+"/modules"
        def execute(cmd):
            r=subprocess.run(cmd,cwd=work,capture_output=True,timeout=1800)
            if r.returncode or r.stderr:
                raise RuntimeError(f"{cmd} exit {r.returncode} {r.stderr[-4000:]!r}")
            return r.stdout
        info={"arch":platform.machine(),"system":platform.system(),"host":job["profile"],
              "affinity":sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else None,
              "compiler":execute([job["compiler"],"--version"]).decode().splitlines()[0],
              "env":job["env"],"source":{},"runs":{}}
        for name,raw in job["files"].items():
            f=Path(work)/name
            f.parent.mkdir(parents=True,exist_ok=True)
            f.write_bytes(raw.encode())
            info["source"][name]=hashlib.sha256(f.read_bytes()).hexdigest()
        trace=None
        for mode,cmd in job["commands"].items():
            execute(cmd)
            raw=execute(["./"+mode])
            if trace is not None and trace!=raw:raise ValueError("checked disagreement")
            trace=raw
            info["runs"][mode]={"cmd":cmd,"sha256":hashlib.sha256(raw).hexdigest()}
    info["cleaned"]=not Path(work).exists()
    print(json.dumps({"info":info,"trace":trace.decode()}))

def audit(host,info,raw,files):
    check(info["source"]=={k:digest(x.encode()) for k,x in files.items()},"inputs")
    darwin=host=="darwin-clang"
    check(info["arch"]==("arm64" if darwin else "x86_64") and
          info["system"]==("Darwin" if darwin else "Linux") and info["host"],"platform")
    check(info["affinity"]==(None if darwin else [0,1]) and info["env"]==environment(host)
          and info["cleaned"] is True,"worker settings or cleanup")
    check(info["runs"]=={m:{"cmd":c,"sha256":digest(raw)} for m,c in commands(host).items()},"runs")
    check(info["compiler"].startswith({"linux-gcc":"g++","linux-clang":"Ubuntu clang","darwin-clang":"Apple clang"}[host]),"compiler")

def archive(central,h):
    return central.replace(b'"3.0.1"',b'"3.6.0"') if h=="darwin-clang" else central

def verify(raw):
    from itertools import product,combinations
    rows=strict_load(raw)
    check(len(rows)==2 and json.dumps(rows[0][2])==json.dumps(rows[1][2]),"independent precision agreement")
    for row,bits in zip(rows,LEVELS):
        check(row[:2]==[bits,"3.0.1"],"versions")
    data=rows[0][2]
    check([r[0] for r in data]==list(map(''.join,product('12',repeat=3))),"coverage")
    records=[]
    e=Q(1,10**8)
    for word,u0,legs,steps,end in data:
        check(all(type(k) is int for k in (u0,steps,end)) and type(legs) is list,"integer fields")
        ds=list(map(int,word))
        check(len(legs)==sum(ds) and 2*len(legs)<=steps<20000 and 1088<end*e<1105,"horizon")
        u=Q(3,2)
        for d in reversed(ds):u=d+1/u
        p=[v/(1+u+u*u) for v in [-u,1+u,u*(1+u)]]
        check(abs(u-u0*e)<Q(1,1000),"initial")
        # Enclose the round-curvature correction independently. The fractional
        # linear ratio is increasing on this positive denominator interval.
        den=10**30
        root=isqrt(65545*den**2)
        for t in (Q(root,256*den),Q(root+1,256*den)):
            pos=[1+t*(3*v-1) for v in p[1:]]
            check(pos[0]>0 and u0*e<pos[1]/pos[0]<(u0+1)*e,"corrected initial bin")
        era=[u0*e]
        last=0
        for j,(b,t,n,s,r,*xyz) in enumerate(legs,1):
            check(all(type(v) is int for v in (b,t,n,s,r,*xyz)) and 0<=b<3,"leg schema")
            check(last<t<s<1088*10**8 and n*e>Q(52,100) and p[b]<0,"event")
            # Initially n_b=1/128. Its speed is below ten on the slab.
            check(t*e>Q(1,20) and n*e<Q(132,100),"impossible witness")
            last=s
            check(len(xyz)==3 and type(b) is int and b in range(3),"axis")
            p=[(x+v)/(1+2*p[b])-v for i,x in enumerate(p) for v in [1 if i==b else -1]]
            check(max(abs(x-e*y)+e for x,y in zip(p,xyz))<Q(7,1000),"reflection")
            q=sorted(x*e for x in xyz)
            check(-3*e<=sum(q)-1<=0 and abs(sum(x*x for x in q)-1)<Q(1,50000),"plateau consistency")
            check(q[0]<-Q(1,5) and q[1]>Q(3,10) and q[2]-q[1]>Q(12,100),"simple")
            check(q[2]/(q[1]+e)<=r*e+e and r*e<=(q[2]+e)/q[1],"record from spectrum")
            u=sorted(p)[2]/sorted(p)[1]
            new=j in [ds[0],sum(ds[:2])]
            check(abs(u-r*e)+e<(Q(14,1000) if new else Q(3,100)),"ratio")
            if new:era.append(r*e)
        check({l[0] for l in legs}=={0,1,2} and [int(x) for x in era]==ds,"code")
        check(all((r+e<Q(174,100) if d==1 else r>Q(237,100)) for r,d in zip(era,ds)),"digit bands")
        records.append(era)
    for a,b in combinations(records,2):
        check(abs(a[0]-b[0])-e>Q(364,10000) and max(abs(x-y) for x,y in zip(a,b))-e>Q(9965,10000),"separation")
    check(sum(r[3] for r in data)==9368,"published step total")
    print("PASS 8 records, 36 transverse pulses,",sum(r[3] for r in data),"steps per precision, 28 pairs")

def main():
    files=snapshot()
    central=TRACE.read_bytes()
    verify(central)
    saved=strict_load(RECEIPTS.read_bytes())
    check(set(saved)==set(COMPILER) and len({inf["host"] for inf in saved.values()})==3,"host coverage")
    for h,inf in saved.items():audit(h,inf,archive(central,h),files)
    print("PASS six build receipts, release + ASan/UBSan/-ftrapv on linux-gcc, linux-clang, darwin-clang")

if __name__=="__main__":main()
