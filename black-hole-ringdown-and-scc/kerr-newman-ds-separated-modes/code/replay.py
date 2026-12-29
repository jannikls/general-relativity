#!/usr/bin/env python3
"""Verify the stored release and instrumented outputs, or reproduce a chosen table."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
LIMITS = dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", GRPROOF_LOCAL_MAX_THREADS="2")
COMMON = ["-std=c++20", "-pthread", "-Iinclude", "-ffp-contract=off"]
BUILDS = {
    "release": ["-O2"],
    "instrumented": ["-O1", "-fsanitize=address,undefined", "-ftrapv",
                     "-fno-sanitize-recover=all", "-fno-omit-frame-pointer", "-no-pie"]
}
LINK = ["-lflint", "-lgmp", "-lmpfr"]
HEADERS = ("include/grproof/arb_core.hpp", "include/grproof/ode_taylor.hpp")
DIRECTORIES = ("r2", "r3", "r3/axis", "r3/coupled", "r3/retro")


def check(ok, label):
    if not ok:
        raise ValueError(str(label))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_table(folder, name, jobs):
    """Match both byte streams against the source, inputs and per-job records."""
    path = folder / "cert" / (name + ".cpp")
    key = path.resolve().relative_to(ROOT).as_posix()
    rec = json.loads((folder / "receipts" / (name + ".json")).read_text())
    check(rec["source"] == key and rec["source_sha256"] == digest(path.read_bytes()), key)
    inp = path.with_suffix(".jobs").read_bytes()
    check(inp == "".join(x + "\n" for x in jobs).encode() and
          rec["jobs_sha256"] == digest(inp), key + " jobs")
    check(rec["headers_sha256"] == {p: digest((ROOT/p).read_bytes()) for p in HEADERS},
          key + " headers")
    check(rec["flags"] == COMMON and rec["builds"] == BUILDS and rec["link"] == LINK,
          key + " build flags")
    check(rec["arch"] == "x86_64" and rec["libflint-dev"] == "3.0.1-3.1build1" and
          rec["compiler"].startswith("g++ (Ubuntu 13.3.0-"), key + " environment")
    check(len(rec["pairs"]) == len(jobs) > 0, key + " pair count")
    raw = {"release": (folder/"results"/(name+".txt")).read_bytes(),
           "instrumented": (folder/"instrumented"/(name+".txt")).read_bytes()}
    check(raw["release"] == raw["instrumented"], key + " builds disagree")
    check(rec["tables_sha256"] == {k: digest(v) for k,v in raw.items()}, key + " table hashes")
    outputs, pos = [], 0
    for i, (args, row) in enumerate(zip(jobs,rec["pairs"],strict=True)):
        check(i == row["index"] and args == row["args"], key + " invocation")
        n = row["bytes"]
        check(isinstance(n,int) and n > 0 and pos+n <= len(raw["release"]), key + " byte count")
        for tag in BUILDS:
            data = raw[tag][pos:pos+n]
            check(digest(data) == row[tag+"_sha256"] and data.endswith(b"\n"),
                  f"{key} {tag} job {i}")
        outputs.append(data)
        pos += n
    check(pos == len(raw["release"]), key + " incomplete table")
    return outputs


def receipt(folder, name, jobs):
    outputs = read_table(folder, name, jobs)
    check(all(x.count(b"\n") == 1 for x in outputs), name + " line count")
    return [x.decode().split() for x in outputs]


def inventory():
    entries = {}
    for d in DIRECTORIES:
        root = ROOT / d
        stems = {p.stem for p in (root/"cert").glob("*.cpp")}
        for sub,ext in [("cert","jobs"),("results","txt"),("instrumented","txt"),("receipts","json")]:
            check(stems == {p.stem for p in (root/sub).glob("*."+ext)}, d+" "+sub)
        for stem in sorted(stems):
            p = root/"cert"/(stem+".cpp")
            entries[p.relative_to(ROOT).as_posix()] = p
    check(len(entries) == 25, "certificate inventory")
    return entries


def reproduce(source, jobs, data, index):
    """Compile both executables in a temporary directory and compare their stdout."""
    todo = list(range(len(jobs))) if index is None else [index]
    check(all(0 <= i < len(jobs) for i in todo), "index outside this table")
    env = dict(os.environ, **LIMITS)
    with tempfile.TemporaryDirectory() as work:
        here = Path(work)
        for file in HEADERS:
            p = here/file
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes((ROOT/file).read_bytes())
        (here/"main.cpp").write_bytes(source.read_bytes())
        for tag,extra in BUILDS.items():
            subprocess.run(["g++", *COMMON, *extra, "main.cpp", "-o", tag, *LINK],
                           cwd=here, env=env, check=True)
            for i in todo:
                p = subprocess.run(["./"+tag,*jobs[i].split()], cwd=here, env=env,
                                   check=True, capture_output=True)
                check(not p.stderr and p.stdout == data[i], f"{tag} job {i} mismatch")
        print(f"PASS reproduced {len(todo)} pairs for {source.relative_to(ROOT)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", help="recompile one relative source path or 'all'")
    parser.add_argument("--index", type=int, help="zero-based job number within one --run source")
    args = parser.parse_args()
    programs = inventory()
    if args.run is not None and args.run != "all" and args.run not in programs:
        parser.error("provide a relative certificate path such as r3/cert/rate.cpp")
    if args.index is not None and args.run not in programs:
        parser.error("--index requires one --run source")
    count = 0
    for name,p in programs.items():
        jobs = p.with_suffix(".jobs").read_text().splitlines()
        data = read_table(p.parent.parent, p.stem, jobs)
        count += len(data)
        if args.run in ("all",name):
            reproduce(p, jobs, data, args.index)
    check(count == 1691, "total pair count")
    print(f"PASS {count} paired outputs across {len(programs)} certificates, all source and job hashes")


if __name__ == "__main__":
    main()
