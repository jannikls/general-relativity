#!/usr/bin/env python3
"""Build and run the complete interval calculation sequentially in a fresh directory."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
RECORDS = ROOT / "records"
FLAGS = ["-std=c++20", "-Wall", "-Wextra", "-Werror", "-pthread", "-ffp-contract=off"]
LIBS = ["-lflint", "-lmpfr", "-lgmp"]
CHECKED = ["-O1", "-ftrapv", "-fsanitize=address,undefined", "-fno-omit-frame-pointer",
           "-fno-sanitize-recover=all"]
THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
               "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")


def run(args, cwd, env, failure=None):
    cmd = [str(x) for x in args]
    proc = subprocess.run(cmd, capture_output=True, cwd=cwd, env=env)
    if failure is not None:
        if proc.returncode != 1 or proc.stderr != failure or proc.stdout:
            raise RuntimeError(f"Unexpected result of negative test {cmd}: {proc!r}")
    elif proc.returncode or proc.stderr:
        raise RuntimeError(f"{cmd} exited with {proc.returncode}\n{proc.stderr.decode(errors='replace')}")
    return proc.stdout


def compare(name, output, expected):
    if output != expected:
        raise ValueError(f"{name} diverged\nactual {output!r}\nexpected {expected!r}")
    print("PASS", name, hashlib.sha256(output).hexdigest(), flush=True)
    return output


def replay(stage, quick=False, sanitize=False, negative=False, tasks=None):
    env = dict(os.environ, **{k: "1" for k in THREAD_VARS})
    env.update(TMPDIR=str(stage), CLANG_MODULE_CACHE_PATH=str(stage/"cache"),
               ASAN_OPTIONS="quarantine_size_mb=32:halt_on_error=1", UBSAN_OPTIONS="halt_on_error=1")
    prefix = env.get("FLINT_PREFIX", "/opt/homebrew" if sys.platform == "darwin" else "")
    extras = ["-isystem", prefix + "/include", "-L" + prefix + "/lib"] if prefix else []
    compiler = env.get("CXX", "c++")
    print(run([compiler, "--version"], stage, env).decode().splitlines()[0], flush=True)
    if quick:
        tasks = ["bessel", "reduce"]
    print("Serial", "checked" if sanitize else "release",
          " ".join(tasks) if tasks else "complete", "replay", flush=True)
    shutil.copytree(SRC, stage/"src")
    compiled = set()

    def build(tag):
        target = stage / tag
        if tag not in compiled:
            args = [compiler, *FLAGS, *(CHECKED if sanitize else ["-O2"]), *extras,
                    stage/"src"/(tag+".cpp"), *LIBS, "-o", target]
            run(args, stage, env)
            compiled.add(tag)
        return target

    def execute(tag, *args):
        return run([build(tag), *args], stage, env)

    def verify(tag, data):
        file = tag + ".txt"
        compare(file, data, (RECORDS/file).read_bytes())
        (stage/file).write_bytes(data)

    def selected(task):
        return tasks is None or task in tasks

    if selected("bessel"):
        verify("bessel", execute("bessel"))
    saved = (RECORDS/"base.txt").read_bytes().splitlines(True)
    jobs = [("first", "real", 0, 4, "shoot"), ("first", "axis", 4, 7, "shoot"),
            ("first", "well", 7, 12, "well"), ("cloud", "well", 12, 13, "variation"),
            ("cloud", "outer", 13, 16, "coarse")]
    jobs.extend(("cloud", str(j), 16+j, 17+j, "strip") for j in range(16))
    chunks = []
    for tag, arg, start, end, task in jobs:
        expected = b"".join(saved[start:end])
        if selected(task):
            chunks.append(compare(f"{tag} {arg}", execute(tag, arg), expected))
        else:
            chunks.append(expected)
    if all(selected(task) for *_, task in jobs):
        verify("base", b"".join(chunks))
    else:
        (stage/"base.txt").write_bytes(b"".join(chunks))
    if selected("direct"):
        verify("direct", execute("well_check", "direct"))
    for name in ("inner", "outer"):
        if selected(name):
            verify(name, execute(name))
    if selected("reduce"):
        for file in ("bessel.txt", "inner.txt", "outer.txt"):
            if not (stage/file).exists():
                shutil.copyfile(RECORDS/file, stage/file)
        verify("reduce", execute("reduce"))
    if negative:
        for tag, old, new, expected in [("bessel", "10*j0-2*k", "10*j0+2*k", b"SG overlap"),
                                        ("inner", "l=A(2)/5", "l=A(3)/5", b"log resonance")]:
            src = (stage/"src"/(tag+".cpp")).read_text()
            if src.count(old) != 1:
                raise ValueError("Missing or repeated mutation site " + tag)
            mutant = tag + "_mutant"
            (stage/"src"/(mutant+".cpp")).write_text(src.replace(old, new))
            run([build(mutant)], stage, env, failure=expected)
            print("PASS rejected", tag, "mutation:", expected.decode(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--quick", action="store_true", help="Run Bessel and reduction only with saved inputs")
    group.add_argument("--tasks", choices=("shoot", "well", "strip", "coarse", "variation",
                                          "direct", "bessel", "inner", "outer", "reduce"),
                       nargs="+", help="Recompute selected records only. Use saved values for omitted inputs.")
    parser.add_argument("--sanitize", action="store_true", help="Build with ASan, UBSan and signed overflow traps")
    parser.add_argument("--negative", action="store_true", help="Also compile and reject two altered producers")
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        replay(Path(work), **vars(opts))
