"""Check the sealed release, then reduce its printed balls. No ODE replay here."""
from pathlib import Path
from hashlib import sha256
from flint import arb, ctx
import re, runpy, sys

if not __debug__:
    raise SystemExit("verification requires assertions, disable -O and PYTHONOPTIMIZE")

root = Path("data")
sealed = {}
for line in Path("SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ./")
    path = Path(name)
    assert not path.is_absolute() and ".." not in path.parts and path not in sealed
    sealed[path] = digest
expected = {p for d in ("data", "src", "logs") for p in Path(d).rglob("*")
            if p.is_file() and "__pycache__" not in p.parts}
assert len(sealed) == 180 and expected <= sealed.keys()
for path, digest in sealed.items():
    assert not path.is_symlink() and sha256(path.read_bytes()).hexdigest() == digest, path

ctx.prec = 512
for host in ("seriesA", "seriesB", "seriesC"):
    for path, plan in [(root / (host+".tsv"), "charges"), (root / "additional" / (host+".tsv"), "more")]:
        wanted = {(q,n,p) for line in Path("src", plan+".txt").read_text().splitlines()
                  for q,n in [line.split()] for p in ("256", "512")}
        for line in path.read_text().splitlines():
            if line.startswith("Q\t"):
                continue
            fields = line.split("\t")
            assert len(fields) == 13
            wanted.remove(tuple(fields[:3]))
            v = [arb(x) for x in fields[3:]]
            assert all(x.is_finite() and x > 0 for x in v)
            assert v[7] < arb("1e-18") and v[7].overlaps(sum(v[4:7]))
        assert not wanted
    rows = (root / ("moments-"+host+".log")).read_text().splitlines()
    assert len(rows) == 2
    for p, line in zip((256, 512), rows):
        assert line.startswith(str(p)+" ")
        vals = [arb(t) for t in re.findall(r"\[[^]]+\]", line)]
        targets = [1/arb(504), 1/arb(480), 1/arb(264), -59/(5544*arb.pi()**2)]
        assert len(vals) == 4
        for val, target in zip(vals, targets):
            assert val.is_finite() and val.overlaps(target) and val.rad() < arb("1e-39")
    print(host, "checked 30 angular majorants and two moment evaluations")
extra = (root / "extras.tsv").read_text().splitlines()
more = (root / "additional/seriesC.tsv").read_text().splitlines()
assert extra == [s for s in more if s.split("\t")[2] == "256"]
version, *reports = Path("logs/lean.log").read_text().splitlines()
assert version.startswith("Lean (version 4.37.1,")
names = re.findall(r"^theorem (\w+)", Path("src/RN.lean").read_text(), re.M)
assert len(names) == len(reports) == 44
for name, line in zip(names, reports):
    assert line == f"'RN.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
failures = Path("logs/mutants.log").read_text().splitlines()
assert len(failures) == 24
for i in range(12):
    assert failures[2*i].startswith(f"rejected {i+1} ")
    assert failures[2*i+1].startswith(f"Bad{i+1}.lean:") and ": error:" in failures[2*i+1]
sys.argv = ["reduce.py","0.93","0.96","0.992","0.93843404816","0.93843404825",
            "0.98780448535","0.98780448544","0.96502052040","0.96502052049"]
runpy.run_path("src/reduce.py")
