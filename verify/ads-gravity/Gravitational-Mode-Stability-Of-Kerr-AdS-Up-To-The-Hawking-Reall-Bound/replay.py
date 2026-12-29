if not __debug__: raise SystemExit("Unoptimized Python required")
import os,re,sys,subprocess
from pathlib import Path
from hashlib import sha256
from verify import payload, payload_hash, check
root=Path(__file__).resolve().parent
os.chdir(root)
check(os.getenv("MODAL_PROFILE")=="personal" and not any(os.getenv(v) for v in ("MODAL_TOKEN_ID","MODAL_TOKEN_SECRET")), "Named personal credentials required")
info=subprocess.check_output(["modal","token","info"],text=True)
check(re.search(r"(?m)^\s*Workspace:\s+jannik-21093(?:\s|$)",info),"Unexpected workspace")
import modal
from modal.config import _profile
check(_profile=="personal","Unexpected profile")
print("personal jannik-21093 verified",flush=True)
app=modal.App("kerr-ads-gravitational-modes")
img=(modal.Image.from_registry("ubuntu:24.04",add_python="3.12")
     .apt_install("build-essential","g++","clang","libflint-dev","libgmp-dev","libmpfr-dev")
     .pip_install("python-flint==0.9.0","sympy","numpy","scipy"))
@app.function(image=img,serialized=True,include_source=False,cpu=8,memory=12288,
              max_containers=32,single_use_containers=True,timeout=1800,env={"MODAL_PROFILE":"personal"})
def batch(i,files):
    import os,tempfile,sys,subprocess
    from pathlib import Path
    with tempfile.TemporaryDirectory() as d:
        for f,b in files.items():
            p=Path(d)/f
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(b)
        res=subprocess.run([sys.executable,"-B","worker.py",str(i)],cwd=d,capture_output=True)
        if res.returncode or res.stderr: raise RuntimeError(res.stderr[-2500:])
        return i,os.getenv("MODAL_TASK_ID"),res.stdout.decode().strip(),{p.name:p.read_bytes() for p in Path(d).iterdir() if p.name.startswith("job.") or p.name in ("exact","stationary")}

if __name__=="__main__":
    data=payload()
    print("inputs",payload_hash(data),flush=True)
    jobs={}
    ids=set()
    with app.run():
        print("app",app.app_id,flush=True)
        for i,k,log,files in batch.starmap(((i,data) for i in range(32)),order_outputs=False):
            check(k and k not in ids and i in range(32),"worker")
            ids.add(k)
            if not i:
                exact=files.pop("exact")
                check(exact==Path("symbolic.log").read_bytes(),"derivations")
                print("symbolic",sha256(exact).hexdigest())
                sample=files.pop("stationary").decode()
                if Path("stationary.txt").exists(): check(Path("stationary.txt").read_text()==sample,"stationary")
                print(sample,end="")
                check(files.pop("job.-1")==Path("light.txt").read_bytes(),"light")
                print("light",sha256(Path("light.txt").read_bytes()).hexdigest())
            seq=range(i,256,32)
            check(set(files)=={f"job.{j}" for j in seq} and not jobs.keys() & set(seq),"partition")
            jobs.update({j:files[f"job.{j}"] for j in seq})
            print("shard",i,k,sha256(b"".join(jobs[j] for j in seq)).hexdigest(),"O2=san",log,flush=True)
    check(len(ids)==32 and len(jobs)==256,"worker count")
    full=b"".join(jobs[j] for j in range(256))
    check(full==Path("certificate.txt").read_bytes(),"joined certificate")
    print("PASS 256 release and sanitizer jobs",len(full),sha256(full).hexdigest())
