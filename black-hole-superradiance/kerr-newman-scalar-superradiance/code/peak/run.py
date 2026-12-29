if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
import hashlib,sys,os
from pathlib import Path
from functools import lru_cache

sys.dont_write_bytecode = True
from cover_check import ROOT, load, need

__author__ = "Jannik Schilling"
os.chdir(ROOT)
def sha(x):
    return hashlib.sha256(x).hexdigest()


def source():
    def inline(f):
        for line in Path(f).read_text().splitlines(keepends=True):
            if line.startswith('#include "'):
                yield from inline(line.split('"')[1])
            elif line.strip() != "#pragma once":
                yield line

    # Fit the 64 KiB serialized function limit. Same translation unit on all machines.
    return "".join(
        x.lstrip() for x in inline("kn_zero_leaf_cert.cpp") if not x.lstrip().startswith("//")
    )


def encode(k, n):
    need(0 <= k < 85**n, "digit overflow")
    return "".join(chr(42 + (k // 85**j) % 85) for j in reversed(range(n)))


def jobs(rows, hulls):
    nodes = Path("nodes.txt").read_text().splitlines()
    need(
        len(nodes) == 14784 and [int(x.split()[0]) for x in nodes] == list(range(len(nodes))),
        "sample order",
    )
    coords = sorted(set(z for t in rows for z in t))
    tags = {x: encode(i, 2) for i, x in enumerate(coords)}
    header = (
        "".join(" ".join(map(str, h)) + "\n" for h in hulls)
        + str(len(coords))
        + "\n"
        + " ".join(str(x // 2) for x in coords)
        + "\n"
    )
    args = []
    for i in range(48):
        data = "".join(tags[x] for row in rows[i::48] for x in row)
        args.append(str(i) + "\n" + header + data + "\n" + "\n".join(nodes[i::48]))
    heights = "".join(encode((int(s.split()[2]) + 50) // 100, 7) for s in nodes)
    args.append(
        "48\n"
        + heights
        + "\n"
        + (ROOT / "max1.seed").read_text()
    )
    need(max(map(len, args)) < 128000, "argument length")
    return args


@lru_cache(None)
def arguments():
    return jobs(*load())


def key(args):
    return sha(source().encode()) + " " + sha(b"\0".join(i.encode() for i in args))


