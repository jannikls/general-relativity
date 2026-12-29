"""Recompute all enclosures in order. Never overwrite the reference transcripts."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parent
os.chdir(base)
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", GRPROOF_LOCAL_MAX_THREADS="2")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--both", action="store_true", help="repeat with sanitizers")
parser.add_argument("--save", type=Path, help="copy fresh results to a new file")
args = parser.parse_args()
compiler = os.environ.get("CXX", "clang++")
flags = [compiler, "-std=c++20", "-Wall", "-Wextra", "-Werror", "-I../include"]
libs = ["-lflint", "-lmpfr", "-lgmp"]
prefix = os.environ.get("FLINT_PREFIX")
if prefix:
    flags += ["-isystem", prefix + "/include"]
    libs.insert(0, "-L" + prefix + "/lib")
print(subprocess.check_output([compiler, "--version"], text=True).splitlines()[0])
macros = subprocess.check_output(flags + ["-dM", "-E", "-x", "c++", "-include", "flint/flint.h", "-"],
                                 input="", text=True)
print(next(line for line in macros.splitlines() if line.startswith("#define FLINT_VERSION ")))
for name in ("certify.cpp", "../include/grproof/arb_core.hpp", "roots.txt", "endpoints.txt"):
    print(hashlib.sha256(Path(name).read_bytes()).hexdigest(), name)
cases = Path("roots.txt").read_text().splitlines() + Path("endpoints.txt").read_text().splitlines()
if len(cases) != 45:
    raise ValueError("case inventory")

def integrate(directory, variant, options):
    target = directory / variant
    print(variant, *options, flush=True)
    subprocess.run(flags + options + ["certify.cpp", "-o", str(target)] + libs, check=True)
    blocks = []
    for case in cases:
        out = subprocess.check_output([str(target), *case.split()])
        if not out.startswith(("input " + case + "\n").encode()) or not out.endswith(b"PASS\n"):
            raise ValueError("incomplete case", case)
        blocks.append(out)
    result = b"".join(blocks)
    print(hashlib.sha256(result).hexdigest(), variant, "PASS", len(cases), "cases", flush=True)
    return result

with tempfile.TemporaryDirectory() as work:
    directory = Path(work)
    result = integrate(directory, "release", ["-O2"])
    if args.both:
        instrumented = integrate(directory, "instrumented", ["-O1", "-g", "-fsanitize=address,undefined",
                                 "-fno-sanitize-recover=all", "-fno-omit-frame-pointer", "-ftrapv"])
        if result != instrumented:
            raise ValueError("release and instrumented outputs differ")
        print("PASS byte-identical fresh results from both builds")
    if result == Path("release.log").read_bytes() == Path("instrumented.log").read_bytes():
        print("PASS fresh results identical to both archived records")
    else:
        print("Different printed balls. Checking the phase indices with the new result.")
    log = directory / "fresh.log"
    log.write_bytes(result)
    if args.save:
        with args.save.open("xb") as stream:
            stream.write(result)
    sys.stdout.flush()
    subprocess.run([sys.executable, "-B", "../count/phase.py", str(log)], check=True)
