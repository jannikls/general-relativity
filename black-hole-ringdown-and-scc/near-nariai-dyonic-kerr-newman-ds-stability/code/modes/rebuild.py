"""One-command reconstruction of the radiative mode certificate."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  GRPROOF_LOCAL_MAX_THREADS="2", PYTHONDONTWRITEBYTECODE="1")


def run(script, *args):
    subprocess.run([sys.executable, "-B", str(ROOT/script), *args], cwd=ROOT, check=True)


def controls():
    # Negative controls are run in fresh copies, without access to any receipts.
    with tempfile.TemporaryDirectory() as work:
        for script, file, before, after, failure in [
                ("det_identity.py", "det.cpp", "H=b*hull", "H=hull", "missing b in determinant enclosure"),
                ("det_identity.py", "det.cpp", "128*H*sq(p*t)", "64*H*sq(p*t)", "determinant polynomial"),
                ("spin.py", "intertwiner.tsv", "\t-1/4\n", "\t1/4\n", "failed polynomial identity")]:
            for name in (script,"intertwiner.tsv","det.cpp"):
                src=(ROOT/name).read_text()
                if name==file:
                    if before not in src:
                        raise ValueError(f"missing control target {before}")
                    src=src.replace(before,after,1)
                (Path(work)/name).write_text(src)
            trial=subprocess.run([sys.executable,"-B",script], cwd=work, capture_output=True, text=True)
            if trial.returncode==0 or failure not in trial.stderr:
                raise RuntimeError(f"control {before} did not fail as expected {trial.stderr[-800:]}")
            print(f"PASS rejected live mutation {before.strip()} -> {after.strip()}",flush=True)


if __name__=="__main__":
    run("identities.py")
    controls()
