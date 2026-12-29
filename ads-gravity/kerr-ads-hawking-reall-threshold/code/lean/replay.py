#!/usr/bin/env python3
"""Read the recorded evidence or run a clean Lean kernel replay in a temporary directory."""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from mutations import CASES, mutant

HERE = Path(__file__).resolve().parent
PROJECT = ["lean-toolchain", "lakefile.toml", "lake-manifest.json",
           "KerrAdS.lean", "CheckAxioms.lean", "mutations.py"]
MODULES = sorted(p.relative_to(HERE).as_posix() for p in (HERE/"KerrAdS").glob("*.lean"))
FILES = PROJECT + MODULES
MATHLIB = "58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inventory():
    names, count = [], 0
    for p in ["KerrAdS.lean", *MODULES]:
        text = (HERE/p).read_text(encoding="utf-8")
        require(not re.search(
            r"\b(?:sorry|admit|native_decide|axiom|unsafe|sorryAx|run_tac|run_cmd|extern|"
            r"implemented_by|opaque)\b", text), p)
        stack = []
        for line in text.splitlines():
            if line.startswith("namespace "):
                stack.append(line.split()[1])
            elif line.startswith("end "):
                require(stack.pop() == line.split()[1], p)
            elif m := re.fullmatch(r"(theorem|def|structure) ([^ (:{]+).*", line):
                names.append(".".join([*stack, m[2]]))
                count += int(m[1] == "theorem")
        require(not stack, p)
    require(len(names) == len(set(names)) == 305 and count == 161, "declaration inventory")
    key = ["pointwiseA", "projectedA", "separatedA", "Scalar.Moving.lemmaS",
           "Scalar.Moving.maps_solution", "Scalar.scalar_real", "Scalar.trace_determinant"]
    require(all("KerrAdS."+x in names for x in key), "missing principal result")
    commands = "module\nimport KerrAdS\n\n" + "".join("#print axioms "+n+"\n" for n in names)
    require(commands == (HERE/"CheckAxioms.lean").read_text(encoding="utf-8"), "name coverage")
    return names, count


def dependencies():
    require((HERE/"lean-toolchain").read_text().strip() == "leanprover/lean4:v4.37.1", "Lean")
    packages = json.loads((HERE/"lake-manifest.json").read_text())["packages"]
    pins = {p["name"]:p["rev"] for p in packages}
    require(len(pins) == len(packages) == 9 and pins.get("mathlib") == MATHLIB, "pins")
    return pins


def check_axioms(text, names):
    seen, used = {}, set()
    for line in text.splitlines():
        if line.startswith("'KerrAdS."):
            m = re.fullmatch(r"'(.+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)", line)
            require(m and m[1] not in seen, line)
            deps = set((m[2] or "").split(", ")) - {""}
            require(deps <= ALLOWED, line)
            used.update(deps)
            seen[m[1]] = deps
    require(list(seen) == names and used == ALLOWED, "incomplete axiom output")
    return seen


def check_tests(lines, keys):
    require(len(CASES) == 13 and len(lines) == 2*len(CASES), "test count")
    for i, (module, old, new) in enumerate(CASES):
        name, _, _ = mutant(i)
        expected = f"CASE {i:02} {module} {keys[name]} {old!r} -> {new!r}"
        require(lines[2*i] == expected, name)
        require(re.fullmatch("REJECT "+re.escape(name)+r":\d+:\d+ exit=1 diagnostics=[1-9]\d* .+",
                             lines[2*i+1]), "expected proof failure "+name)


def recorded(names, pins):
    for name, key in [
        ("digests.tsv", "74a204e466ff913cd77bbaece7f2e54e44482e19058e326d251c79fc13b1c000"),
        ("public.log", "dbe2713ca7ba5321d7f25704e9327ca3ed796ce9a362bb98634a507fb7c235b0"),
        ("verification.log", "f6a0b662cec9a0dd2144bb7f7ae2eb7c2140aff9e501de34d1ab88267c01dbe3")]:
        require(sha256((HERE/name).read_bytes()).hexdigest() == key, name)
    with (HERE/"digests.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    archived = {r["file"]:r["archived_sha256"] for r in rows}
    keys = {r["file"]:r["public_sha256"] for r in rows}
    observed = {p:sha256((HERE/p).read_bytes()).hexdigest() for p in FILES}
    for i in range(len(CASES)):
        name, source, _ = mutant(i)
        observed[name] = sha256(source.encode()).hexdigest()
    require(len(keys) == len(rows) == 38 and keys == observed, "public digest mismatch")

    def transcript(path, digests, public):
        log = (HERE/path).read_text(encoding="utf-8")
        main, tests = log.split("MUTATIONS\n")
        require("Lean (version 4.37.1," in main and "Lean version 4.37.1" in main, "version")
        require("No project build products" in main and "Build completed successfully" in main,
                "incomplete build")
        require(not re.search(r"error:|warning:|sorryAx|native_decide", main), "unexpected diagnostic")
        lines = main.splitlines()
        for p, sha in pins.items():
            require(p+" "+sha in lines, p)
        for p in FILES:
            require(f"{digests[p]}  {p}" in lines, "input "+p)
        for p in MODULES:
            require("Built KerrAdS."+Path(p).stem+" " in main, "missing module "+p)
        deps = check_axioms(main, names)
        if public:
            require("arm64-apple-darwin" in main, "public run architecture")
            require(tests.splitlines()[0] == "$ lake env python3 -B mutations.py", "test command")
            check_tests(tests.splitlines()[1:-2], digests)
        else:
            require("x86_64-unknown-linux" in main, "earlier run architecture")
            check_tests(tests.splitlines()[:-1], digests)
        return deps

    deps = transcript("public.log", keys, True)
    prior = transcript("verification.log", archived, False)
    changes = {n for n in names if prior[n] != deps[n]}
    require(changes == {"KerrAdS.Star.Jet"} and not prior["KerrAdS.Star.Jet"]
            and deps["KerrAdS.Star.Jet"] == ALLOWED, "unexpected axiom report difference")
    return keys, deps


def rebuild(names, pins, keys, deps):
    # The fresh project contains source only. No project build cache is copied.
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               GRPROOF_LOCAL_MAX_THREADS="2", LEAN_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               MATHLIB_CACHE_PARALLEL_MAX="2", RAYON_NUM_THREADS="1", MATHLIB_NO_CACHE_ON_UPDATE="1")
    with tempfile.TemporaryDirectory(prefix="kerr-lean-") as tmp:
        folder = Path(tmp)
        for path in FILES:
            (folder/path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(HERE/path, folder/path)

        def run(*args, capture=True):
            result = subprocess.run(args, cwd=folder, env=env, encoding="utf-8",
                                    stdout=subprocess.PIPE if capture else None, check=True)
            return result.stdout.strip() if capture else ""

        require(not (folder/".lake").exists(), "unexpected prior build")
        lake = run("lake", "--version")
        require("Lean version 4.37.1" in lake, "Lake toolchain")
        print(lake, flush=True)
        # Fetch only the exact pinned commits and the imports required by this project.
        for pkg in json.loads((folder/"lake-manifest.json").read_text())["packages"]:
            target = ".lake/packages/"+pkg["name"]
            run("git", "init", "--quiet", target)
            git = ("git", "-C", target, "-c", "pack.threads=1", "-c", "index.threads=1",
                   "-c", "checkout.workers=1")
            run(*git, "remote", "add", "origin", pkg["url"])
            run(*git, "fetch", "-q", "--depth", "1", "--no-tags", "origin", pkg["rev"])
            run(*git, "checkout", "-q", "--detach", pkg["rev"])
        run("lake", "--no-ansi", "exe", "cache", "get", "KerrAdS", capture=False)
        version = run("lake", "env", "lean", "--version")
        require("Lean (version 4.37.1," in version, "Lean toolchain")
        print(version, flush=True)
        for p, rev in pins.items():
            git = ("git", "-C", ".lake/packages/"+p)
            require(run(*git, "rev-parse", "HEAD") == rev, p)
            require(not run(*git, "status", "--porcelain", "--untracked-files=no"), "modified "+p)
            print(p, rev)
        require(not (folder/".lake/build").exists(), "unexpected project build products")
        for p in FILES:
            print(keys[p]+"  "+p)
        run("lake", "--no-ansi", "--wfail", "build", capture=False)
        for p in FILES:
            require(sha256((folder/p).read_bytes()).hexdigest() == keys[p], "changed input "+p)
        reports = run("lake", "env", "lean", "CheckAxioms.lean")
        actual = check_axioms(reports, names)
        for decl in names:
            if decl == "KerrAdS.Star.Jet":
                require(actual[decl] in (set(), ALLOWED), "unrecognized structure report")
            else:
                require(actual[decl] == deps[decl], "axiom report differs for "+decl)
        print(reports)
        results = run("lake", "env", sys.executable, "-B", "mutations.py")
        check_tests(results.splitlines(), keys)
        print(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true", help="also compile and run every test locally")
    args = parser.parse_args()
    names, count = inventory()
    pins = dependencies()
    keys, deps = recorded(names, pins)
    print(f"PASS both Lean 4.37.1 records and input digests. {len(names)} declarations,"
          f" {count} theorems, {len(CASES)} recorded rejections per run.")
    print("The 161 theorem reports agree. Star.Jet (a structure) differs as documented.")
    print("Axiom union [propext, Classical.choice, Quot.sound]")
    if args.build:
        rebuild(names, pins, keys, deps)
        print("PASS fresh public build, all axiom reports and live rejections.")
    else:
        print("No Lean process invoked. Use --build for a fresh kernel run.")


if __name__ == "__main__":
    main()
