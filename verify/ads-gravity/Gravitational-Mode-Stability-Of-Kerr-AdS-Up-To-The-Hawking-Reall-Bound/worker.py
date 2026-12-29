if not __debug__: raise SystemExit("Unoptimized Python required")
import concurrent.futures as cf
import os, platform, sys, subprocess as sp
from pathlib import Path

def run(*a):
    p=sp.run(a,capture_output=True,timeout=1200)
    if p.returncode or p.stderr:
        raise RuntimeError((a,p.returncode,p.stderr[-1600:]))
    return p.stdout

if __name__=="__main__":
    if platform.system()!="Linux" or not os.getenv('MODAL_TASK_ID') or os.getenv("MODAL_PROFILE")!="personal":
        raise RuntimeError("Run via replay.py on personal Modal")
    os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    shard=int(sys.argv[1])
    if shard not in range(32): raise ValueError("shard")
    print(platform.machine(),platform.python_version(),run("clang++","--version").splitlines()[0].decode(),
          run("dpkg-query","-W","libflint-dev").strip().decode(),run(sys.executable,"-B","-c","import sympy;print(sympy.__version__)").strip().decode())
    jobs=list(range(shard,256,32))+([-1] if not shard else [])
    for name,args in [("O2",["-O2"]),("san",["-O1","-fsanitize=address,undefined","-fno-sanitize-recover=all","-ftrapv","-fno-omit-frame-pointer"])]:
        run("clang++","-std=c++20","-pthread","-Iinclude",*args,"certify.cpp","-o",name,"-lflint","-lmpfr","-lgmp")
        def compute(j):
            b=run("./"+name,str(j))
            if name=="san" and b!=Path(f"job.{j}").read_bytes(): raise ValueError(f"sanitizer job {j}")
            if name=="O2": Path(f"job.{j}").write_bytes(b)
        with cf.ThreadPoolExecutor(8) as pool:
            exact=pool.submit(run,sys.executable,"-B","derive.py") if shard==0 and name=="O2" else None
            list(pool.map(compute,jobs))
            if exact: Path("exact").write_bytes(exact.result())
    if not shard: Path("stationary").write_bytes(run(sys.executable,"-B","stationary.py"))
