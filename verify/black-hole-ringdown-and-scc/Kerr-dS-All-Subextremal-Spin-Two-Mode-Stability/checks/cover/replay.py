"""Decode the archived trees. Optionally recompute each leaf in Python and C++."""
from collections import Counter
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import zlib

if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT = Path(__file__).resolve().parent

def decode():
    forest = json.loads((ROOT / "forest.json").read_text())
    assert len(forest) == 24
    records = []
    for p, tree in enumerate(forest):
        data = zlib.decompress(base64.b64decode(tree["tree"],validate=True))
        assert hashlib.sha256(data).hexdigest() == tree["digest"]
        it = iter(data)
        def walk(a,b,c,depth):
            flag = next(it)
            assert flag in [0,1,2] and depth <= 7
            if flag:
                yield p,depth,a,b,c,flag
            else:
                for dz in (0,1):
                    for dy in (0,1):
                        for dx in (0,1):
                            yield from walk(2*a+dx,2*b+dy,2*c+dz,depth+1)
        leaves = list(walk(p%2, p//2%2, p//4%2, 1))
        assert next(it,None) is None
        assert sum(8**(7-v[1]) for v in leaves) == 8**6
        assert max(v[1] for v in leaves) == tree["max_depth"]
        assert sum(v[5]==1 for v in leaves) == tree["plain"]
        assert sum(v[5]==2 for v in leaves) == tree["bent"]
        records.extend(leaves)
    assert len(records) == len(set(records)) == 107047
    assert Counter(row[5] for row in records) == {1:89639,2:17408}
    raw = ''.join(' '.join(map(str,row))+'\n' for row in records).encode()
    print("PASS 3 charts, 24 octants, depth <= 7, 107047 leaves (89639 plain, 17408 bend)")
    print("Leaf address SHA256", hashlib.sha256(raw).hexdigest(), flush=True)
    return forest,raw

def regenerate(forest):
    import bounds
    for bits in (128,192):
        bounds.ctx.prec = bits
        for p, cert in enumerate(forest):
            actual = bounds.region(p)
            for key in ["plain","bent","max_depth","digest"]:
                assert actual[key] == cert[key], (bits,p,key)
        print(f"PASS Arb subdivision and labels at {bits} bits", flush=True)

def native(rows):
    extra = []
    for base in ("/opt/homebrew", "/usr/local"):
        if (Path(base)/"opt/flint/include/flint/arb.h").is_file():
            for lib in ("flint","gmp","mpfr"):
                extra.extend([f"-I{base}/opt/{lib}/include", f"-L{base}/opt/{lib}/lib"])
            break
    with tempfile.TemporaryDirectory() as work:
        for stem in ("check","stress"):
            cmd = shlex.split(os.environ.get("CXX","c++")) + ["-std=c++20","-O2"]
            cmd += extra + shlex.split(os.environ.get("CPPFLAGS",""))
            cmd += [str(ROOT/(stem+".cpp")),"-o",stem]
            cmd += shlex.split(os.environ.get("LDFLAGS","")) + ["-lflint","-lmpfr","-lgmp"]
            subprocess.run(cmd, check=True, cwd=work)
            exe = ["./"+stem]
            subprocess.run(exe,cwd=work,input=rows if stem=="check" else None,check=True)
            if stem == "check":
                bad = b'0 1 0 0 0 1\n'+rows.split(b'\n',1)[1]
                negative = subprocess.run(exe,input=bad,cwd=work,capture_output=True)
                assert negative.stderr.startswith(b"FAIL 128 0/1/0,0,0")
            else:
                negative = subprocess.run(exe+["widen"],cwd=work,capture_output=True)
                assert negative.stderr.startswith(b"TS box failed")
            assert negative.returncode == 1
            print(f"PASS {stem} widened-domain negative control", flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cover",action="store_true")
    parser.add_argument("--native",action="store_true")
    args = parser.parse_args()
    forest,rows = decode()
    if args.cover:
        subprocess.run([sys.executable,"-B",str(ROOT / "scaling.py")], check=True)
        regenerate(forest)
    if args.native:
        native(rows)
