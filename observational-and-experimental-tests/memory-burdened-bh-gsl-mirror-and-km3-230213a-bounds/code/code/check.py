"""Check the frozen release."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, re, sys

if not __debug__:
    raise SystemExit("run without -O")
if sys.argv[1:]:
    raise SystemExit("usage: python3 -B code/check.py")

hosts = ("arm64", "linux_a", "linux_b")
sha = lambda b: hashlib.sha256(b).hexdigest()
digest = lambda name: sha(Path(name).read_bytes())

# Pin the exact inventory and hashes. Mask ONLY our own checksum to break
# the circular dependency. Authenticate the verifier externally before use.
manifest = Path("SHA256SUMS")
assert manifest.is_file() and not manifest.is_symlink()
raw = manifest.read_bytes()
masked, count = re.subn(rb"(?m)^[0-9a-f]{64}  code/check\.py$", b"SELF  code/check.py", raw)
assert count == 1 and sha(masked) == "ab111f74fd1891336f90f0c4692f198c63d9e9b65910b41d81293cf6b47b485c", "changed manifest"
# Independently bind the verifier text, including whitespace. Only its
# manifest pin varies when sealing the release. The normalized digest is
# a separate member of the pinned inventory.
verifier, n = re.subn(rb'sha\(masked\) == "[0-9a-f]{64}"', b'PIN', Path("code/check.py").read_bytes())
assert n == 1 and sha(verifier) + "\n" == Path("code/verifier.sha256").read_text(), "changed verifier"
entries = {s[66:]: s[:64] for s in raw.decode("ascii").splitlines()}
paths = list(Path().rglob("*"))
assert not any(p.is_symlink() for p in paths), "symlink in release"
assert {str(p) for p in paths if p.is_dir()} == {"logs","results","code","data"}, "unexpected directory"
assert {str(p) for p in paths if not p.is_dir()} == set(entries) | {"SHA256SUMS"}, "inventory mismatch"
for name, h in entries.items():
    assert Path(name).is_file()
    assert digest(name) == h, name
print("Verified sealed inventory", len(entries))

def interval(t):
    dec = r"\d+(?:\.\d+)?(?:e[+-]?\d+)?"
    if re.fullmatch("-?" + dec, t):
        return Q(t), Q(t)
    m = re.fullmatch(r"\[(?:(-?" + dec + r") )?\+/- (" + dec + r")\]", t)
    assert m, t
    x, radius = Q(m[1] or "0"), Q(m[2])
    return x - radius, x + radius

inputs = {"code/cert.cpp"} | {f"data/{t}.txt" for t in
          "KM IC12 AUG IC9lim AUGlim limits mix dwarfs dmfold thoss chianese".split()}
inputs.update(str(p) for p in Path("data").glob("input*.txt"))
blocks = []
for host in hosts:
    log = Path(f"logs/{host}.txt").read_text()
    assert "removed temporary directory" in log
    assert ("Apple clang version" if host == "arm64" else "c++ (Ubuntu") in log
    assert '#define FLINT_VERSION "' in log
    # Historical compiler logs identify the original labels. The public
    # source is authenticated separately, and emits the same numbers.
    assert "c390e221d7cc812dc052f2aa4bb14e385d08c8f1bca2c267f543ba9ccf75dd6e  code/cert.cpp (archived labels)" in log
    checks = re.findall(r"^([0-9a-f]{64})  ((?:data|code)/[^\n]+)$", log, re.M)
    assert len(checks) == 20 and {file for h, file in checks} == (inputs - {"code/cert.cpp"}) | {"code/cert.cpp (archived labels)"}
    for h, file in checks:
        if file.startswith("data/"): assert digest(file) == h
    if host == "linux_a":
        assert "virtual_limit_KiB 1048576" in log
        assert 0 < int(re.search(r"child_peak_KiB (\d+)", log)[1])*1024 < 2_000_000_000
    lines = Path(f"results/{host}.txt").read_text().splitlines()
    assert len(lines) == 1223 and lines[0] == "BEGIN 256" and lines[611] == "BEGIN 512" and lines[-1] == "PASS"
    for start in (1, 612):
        block = [line.split(" ", 1) for line in lines[start:start+610]]
        blocks.append([(k, interval(x)) for k, x in block])
    print(host, len(checks), "input digests verified, cleanup logged")
for row in zip(*blocks, strict=True):
    assert len({k for k, _ in row}) == 1
    assert max(lo for _, (lo, hi) in row) <= min(hi for _, (lo, hi) in row), row
print("610 rows have simultaneous six-way intersection by exact rational comparisons")

lean = Path("logs/lean.txt").read_text()
assert "version 4.37.1" in lean and digest("code/Mirror.lean") in lean and "removed temporary directory" in lean
assert lean.count("rejected\n") == lean.count("error:") == 6 and "base_success" in lean
assert "warning:" not in lean.split("base_success")[0]
source = Path("code/Mirror.lean").read_text()
names = re.findall(r"^theorem (\w+)", source, re.M)
reports = re.findall(r"^'Audit\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$", lean, re.M)
assert len(names) == 15 and sorted(names) == sorted(reports)
assert not re.search(r"\b(sorry|admit|axiom)\b", source)
print("Lean 4.37.1 transcript agrees with 15 declarations and six rejected edits")
import subprocess
for name, record in [("rational", "rational"), ("saddles", "saddles"), ("observables","observables"), ("screen","screen")]:
    out = subprocess.check_output([sys.executable, "-B", "code/"+name+".py"])
    assert out.replace(b"\r\n",b"\n") == Path("results/"+record+".txt").read_bytes(), name
    print(name, "verified")
print("PASS")
