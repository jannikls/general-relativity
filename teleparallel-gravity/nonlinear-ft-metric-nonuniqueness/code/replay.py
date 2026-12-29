"""Replay the exterior experiments, compare records and validate the Lean transcript."""
import argparse
import csv
import hashlib
import importlib.metadata
import os
from pathlib import Path
import re
import subprocess
import sys
from decimal import Decimal as D

if not __debug__:
    raise SystemExit("Run without Python optimization flags.")
root = Path(__file__).resolve().parent
os.chdir(root)
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", LEAN_NUM_THREADS="2",
                  GRPROOF_LOCAL_MAX_THREADS="2", MODAL_PROFILE="personal",
                  PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0", PYTHONOPTIMIZE="0")
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--figures", action="store_true", help="compare regenerated vector PDFs and labels")
cli.add_argument("--lean", action="store_true", help="run a fresh compilation in the configured Lake project")
args = cli.parse_args()
python = [sys.executable, "-B", "-u"]
def verify_members():
    files = set()
    for line in Path("SHA256SUMS").read_text().splitlines():
        digest, member = line.split("  ", 1)
        p = Path(member)
        assert not p.is_absolute() and ".." not in p.parts and member not in files
        assert hashlib.sha256(p.read_bytes()).hexdigest() == digest, member
        files.add(member)
    print("PASS",len(files),"file hashes",flush=True)

def table():
    data = Path("records/experiment.log").read_text()
    ref = list(csv.reader(Path("records/turns.csv").read_text().splitlines()))[1:]
    assert [r[0] for r in ref] == ["2", "3", "12"]
    for R, *row in ref:
        a = re.search(r"^R "+R+r" pE (\S+) O/\(rM\) (\S+)$",data,re.M)
        b = re.search(r"^signed turn "+R+r" det \S+ T (\S+) maxEL (\S+) .* Ricci\^2 (\S+)",data,re.M)
        physical = [-D(b[1]), D(a[1]), D(b[3]), D(a[2]), D(b[2])]
        assert len(row) == len(physical)
        for actual, expected in zip(physical,map(D,row),strict=True):
            assert actual.quantize(expected) == expected, (R, actual, expected)
    assert D(re.search(r"GL320 vs GL420 (\S+)",data)[1]) < D("2e-171")
    assert D(re.search(r"jump \|e0_R\| (\S+)",data)[1]).quantize(D(".00001")) == D("2.61969")
    print("PASS Table I, all 15 rounded measurements and two finite-part comparisons",flush=True)

if (root/"SHA256SUMS").is_file():
    verify_members()
for spec in Path("requirements.txt").read_text().splitlines():
    name, v = spec.split("==")
    assert importlib.metadata.version(name)==v, "Install the versions in requirements.txt"
subprocess.run(python+["lean/replay.py","--recorded"],check=True)
for job in ["bounds","check_regular","class_check","symbol_check","precision","experiment","check_exterior"]:
    proc = subprocess.run(python+[job+".py"],check=True,stdout=subprocess.PIPE,text=True)
    ref = Path("records",job+".log").read_text()
    if proc.stdout != ref:
        import difflib
        diff = difflib.unified_diff(ref.splitlines(),proc.stdout.splitlines(),n=1)
        raise SystemExit(job+" record differs\n"+"\n".join(diff)[:1400])
    print("PASS", job, "matches its complete record", flush=True)
table()
if args.figures:
    subprocess.run(python+["make_figures.py","--check"],check=True)
if args.lean:
    subprocess.run(["lake","env",*python,"replay.py"],cwd="lean",check=True)
print("PASS all requested checks")
