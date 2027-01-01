"""Integrity checks for the numerical and formal sources and reference data."""
from pathlib import Path
from hashlib import sha256
import sys

PAYLOAD = "e330624da91c5533568850fd116cf749937a71757a1dc6b6fc3e7dea79ab784b"
SELF = "f366b2eb93673467b796011d0fb563b4573c0f9ab510afb97064a33f3c48693f"

def verify():
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError("Verification requires enabled assertions")
    root = Path(__file__).absolute().parent
    def read(name):
        p = root / name
        if p.is_symlink() or not p.is_file():
            raise SystemExit(f"Missing file or link: {name}")
        return p.read_bytes()
    source = read("guard.py")
    if sha256(source.replace(SELF.encode(), b"0"*64, 1)).hexdigest() != SELF:
        raise SystemExit("Guard changed")
    data = read("SHA256SUMS")
    last = (sha256(source).hexdigest()+"  guard.py\n").encode()
    if not data.endswith(last) or sha256(data[:-len(last)]).hexdigest() != PAYLOAD:
        raise SystemExit("Manifest changed")
    for line in data.decode("ascii").splitlines():
        digest, name = line.split("  ", 1)
        if sha256(read(name)).hexdigest() != digest:
            raise SystemExit(f"Digest mismatch: {name}")

if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("Run without arguments")
    verify()
    print("Verified distribution")
