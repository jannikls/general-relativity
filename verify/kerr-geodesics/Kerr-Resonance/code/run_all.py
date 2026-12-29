"""Run from this directory. No stored results enter any geodesic proof."""
if not __debug__: raise RuntimeError("Run without -O")
import os, platform, subprocess, sys, tempfile
from pathlib import Path
from importlib.metadata import version
from importlib.util import find_spec

assert Path(__file__).resolve().parent==Path.cwd()
# Optional local installation on the machine used to prepare the paper.
# Portable archives use the packages installed from requirements.txt.
local=Path.cwd()/".deps"
if (find_spec("flint") is None and (local/"flint").is_dir()
        and sys.platform=="darwin" and platform.machine()=="arm64"):
    sys.path.insert(0,str(local))
    os.environ["PYTHONPATH"]=os.pathsep.join([str(local),*filter(None,[os.getenv("PYTHONPATH")])])
py=[sys.executable,"-B"]
cxx=os.getenv("CXX","clang++")
flags=["-std=c++17","-O3","-fno-fast-math","-ffp-contract=off"]
logs=Path("logs")
logs.mkdir(exist_ok=True)
def run(args,**kw):
    return subprocess.run(args,check=True,text=True,stdout=subprocess.PIPE,**kw).stdout
with (logs/"verification.log").open("w") as log, tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
    def emit(msg):
        print(msg,flush=True)
        print(msg,file=log,flush=True)
    os.environ["TMPDIR"]=temp
    os.environ["CLANG_MODULE_CACHE_PATH"]=str(Path(temp)/"modules")
    emit("Python "+platform.python_version()+" "+platform.machine())
    for pkg in ("sympy","mpmath","python-flint"):
        emit(pkg+" "+version(pkg))
    emit(run([cxx,"--version"]).splitlines()[0])
    checks=("parameters","four_points","endpoint","exact_signs","verify_proof","elementary","verify_sharp",
            "sturm","algebraic","certify_thresholds","crosscheck","certify_cusp","flux_check")
    for name in sorted((*checks,"run_all","tables","curve","figures","audit_manuscript")):
        script=Path(name+".py")
        # Check that every top-level entry point really refuses -O.
        guard=subprocess.run([sys.executable,"-B","-O",str(script)],capture_output=True,text=True)
        assert guard.returncode and "RuntimeError:" in guard.stderr,script
        emit("rejected -O "+str(script))
    for name in checks:
        emit("+ python3 -B "+name+".py")
        result=run(py+[name+".py"])
        if name=="certify_cusp":
            vertices=[line for line in result.splitlines() if line.startswith("vertex ")]
            assert len(vertices)==130
            (logs/"paths.csv").write_text("path,index,a,E,L,Q\n"+"".join(
                ",".join(line.split()[1:])+"\n" for line in vertices))
            result="\n".join(line for line in result.splitlines() if not line.startswith("vertex "))
        emit(result.strip())
    emit("+ python3 -B curve.py")
    (logs/"curve.csv").write_text(run(py+["curve.py"]))
    emit("+ python3 -B tables.py")
    table=run(py+["tables.py"])
    (Path(temp)/"table.dat").write_text(table)
    assert len(table.split())==26412
    emit("170 bits, 26412 entries at scale 2^-41")
    for name in ("outer","tail","fastcover","opt"):
        exe=str(Path(temp)/name)
        emit("+ "+" ".join([cxx,*flags,name+".cpp","-o",name]))
        run([cxx,*flags,name+".cpp","-o",exe])
        out=run([exe],cwd=temp)
        emit(out.strip())
        if name=="outer":
            p,d=(int(s.split()[1]) for s in out.splitlines())
            emit("large d alone "+str(d-p))
        if name=="opt":
            emit("+ opt cusp")
            emit(run([exe,"cusp"],cwd=temp).strip())
    emit("All checks passed.")
