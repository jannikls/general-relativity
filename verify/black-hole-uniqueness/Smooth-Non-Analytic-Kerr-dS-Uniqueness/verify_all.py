#!/usr/bin/env python3
"""Replay the mathematical checks and audit the recorded Lean evidence."""
if not __debug__:
    raise SystemExit("Unoptimized Python required")

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
LEAN = ROOT / "lean"
EVIDENCE = ROOT / "evidence"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    ENV[key] = "1"

# The version and commit are reported in the supplied kernel transcript.
VERSION = "4.37.1"
COMMIT = "6be762c4573d467cf3159beda61a8e74cc269a36"
TRANSCRIPTS = {
    "axioms.log": "a061fd1941f76d1c009f2ab82abe0ac5b17635dd81cc927a4f2ab603f2c5f38e",
    "kernel.log": "20da19efba2fc168ce6f7207a9e9ea1a324ff7c7903cde54847320440552918c",
}
STANDARD = "propext, Classical.choice, Quot.sound"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def passed(message):
    print("PASS ", message, flush=True)


def check_manifest():
    manifest = ROOT / "SHA256SUMS"
    check(not manifest.is_symlink(), "manifest is a symbolic link")
    if not manifest.exists():
        print("No package manifest present. Checking the source tree directly.", flush=True)
        return
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        pair = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        check(pair, f"invalid manifest line {line!r}")
        expected, name = pair.groups()
        path = ROOT / name
        check(not Path(name).is_absolute() and path.resolve() == path
              and path.relative_to(ROOT).as_posix() == name
              and name != manifest.name and name not in seen, f"invalid path {name}")
        check(path.is_file() and sha(path) == expected, f"manifest mismatch for {name}")
        seen.add(name)
    required = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
                if p.is_file() and p != manifest and p.name != ".DS_Store"
                and "__pycache__" not in p.parts}
    check(seen == required, f"manifest inventory differs at {sorted(seen ^ required)}")
    passed(f"package manifest covers {len(seen)} files")


def python_check(script, *args):
    print(f"Running {script}", *args, flush=True)
    return subprocess.check_output([sys.executable, "-B", script, *args],
                                   cwd=ROOT, env=ENV)


def mathematical_checks():
    check(python_check("polarization.py") ==
          b"wave polynomial, 66 directions x 36 entries, PASS\n",
          "incomplete polarization test")
    passed("66 polarized inputs, 36 entries each")
    tensor = python_check("tensor_checks.py")
    check(tensor == (
        b"SymPy 1.14.0, exact coefficient comparisons\n"
        b"PASS  all 36 chiral wave entries, 10 free Weyl coefficients and h\n"
        b"PASS  Bianchi trial for arbitrary complex current, all 24 entries\n"
        b"PASS  real-current commutator, all 36 entries, independent conjugate symbols\n"
        b"PASS  Fang rotating time: equatorial electric and magnetic coefficients, root limits\n"
    ), "tensor checks or SymPy version changed")
    passed("symbolic chiral wave, Bianchi trial, commutator and rotating time")
    for script, record, arguments in (
        ("exact_checks.py", "exact.log", ()),
        ("pd_exact.py", "polynomial.log", ()),
        ("outside_lineage_check.py", "coordinate.log", ()),
        ("referee_metrics.py", "numeric_replay.log", ("140",)),
        ("observations.py", "observations.json", ()),
    ):
        result = python_check(script, *arguments)
        check(result == (EVIDENCE / record).read_bytes(),
              f"{script} did not reproduce evidence/{record}. Check package versions.")
        if record == "numeric_replay.log":
            check(result.count(b"PASS samples 52\n") == 2 and
                  result.endswith(b"PASS precision replay\n"), "incomplete numerical replay")
        if record == "observations.json":
            samples = json.loads(result)
            check(len(samples) == 52 and sum(k.startswith("Q-corner(") for k in samples) == 33,
                  "incomplete observation set")
        passed(f"byte-identical evidence/{record}  {digest(result)}")


def sources():
    """Enumerate the exact Lean tree and derive the independent axiom query."""
    check(not LEAN.is_symlink() and LEAN.is_dir(), "invalid Lean root")
    hashes, modules, declarations = {}, {}, []
    for path in sorted(LEAN.rglob("*")):
        check(not path.is_symlink() and path.name != ".lake", f"unexpected Lean entry {path}")
        if path.is_dir():
            continue
        name = path.relative_to(LEAN).as_posix()
        hashes[name] = sha(path)
        if path.suffix != ".lean":
            continue
        text = path.read_text(encoding="utf-8")
        check(not re.search(r"\b(sorry|admit|native_decide|axiom|unsafe|implemented_by|"
                            r"extern|run_elab|opaque|lemma)\b", text), f"unexpected token in {name}")
        if name == "CheckAxioms.lean":
            continue
        module = name[:-5].replace("/", ".")
        modules[module] = set(re.findall(r"^(?:public )?import (NoHair[\w.]*)$", text, re.M))
        if module == "NoHair":
            continue
        scope, = re.findall(r"^namespace (\S+)$", text, re.M)
        local = [scope + "." + t for t in re.findall(r"^theorem (\S+)", text, re.M)]
        check(local, f"no theorem inventory for {name}")
        declarations.extend(local)
        print(f"  {len(local):2d}  {module}")
    names = sorted(declarations)
    check(len(names) == len(set(names)) == 82 and
          sum(n.startswith("NoHair.Seal.") for n in names) == 38, "unexpected declaration list")
    check(len(hashes) == 16 and len(modules) == 12, "incomplete Lean source inventory")
    imports, pending = set(), ["NoHair"]
    while pending:
        module = pending.pop()
        if module not in imports:
            imports.add(module)
            pending.extend(modules[module])
    check(imports == set(modules), "unreachable local module")
    listed = (LEAN / "CheckAxioms.lean").read_text(encoding="utf-8")
    check(sorted(re.findall(r"^#print axioms (\S+)$", listed, re.M)) == names,
          "source queries do not cover the declaration list")
    query = "import NoHair\n" + "".join(f"#print axioms {n}\n" for n in names)
    hashes["Referee.lean"] = digest(query.encode())
    check((LEAN / "lean-toolchain").read_text().strip() == f"leanprover/lean4:v{VERSION}",
          "unexpected toolchain")
    packages = json.loads((LEAN / "lake-manifest.json").read_bytes())["packages"]
    pins = {p["name"]: p["rev"] for p in packages}
    check(len(pins) == len(packages) == 9 and all(re.fullmatch(r"[a-f0-9]{40}", rev)
          for rev in pins.values()) and pins["mathlib"] == "58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf",
          "unexpected dependency revisions")
    return hashes, sorted(modules), names, query, pins


def axiom_reports(log, names):
    reports = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", log, re.M)
    check(reports == [(name, STANDARD) for name in names] and
          log.count("depends on axioms:") == len(names), "nonstandard or incomplete axiom reports")
    check(not re.search(r"warning:|error:|sorryAx", log, re.I), "Lean diagnostic")


def module_replay(log, modules):
    check(sorted(re.findall(r"^replaying (\S+)$", log, re.M)) == modules,
          "per-module replay list differs from sources")


def recorded_lean():
    for name, value in TRANSCRIPTS.items():
        check(sha(EVIDENCE / name) == value, f"changed Lean transcript {name}")
    ax = (EVIDENCE / "axioms.log").read_text(encoding="utf-8")
    kernel = (EVIDENCE / "kernel.log").read_text(encoding="utf-8")
    hashes, modules, names, query, pins = sources()
    records = re.findall(r"^([0-9a-f]{64})  (.+)$", ax, re.M)
    recorded = [(name, h) for h, name in records if not name.startswith(".lake/")]
    check(sorted(recorded) == sorted(hashes.items()), "Lean source hash mismatch")
    objects = [name for _, name in records if name.startswith(".lake/")]
    check(sorted(objects) == sorted(".lake/build/lib/lean/" + m.replace(".", "/") + ".olean"
                                    for m in modules), "incomplete recorded object inventory")
    for log, copies in ((ax, 1), (kernel, 2)):
        matched = re.findall(r"^(.+): OK$", log, re.M)
        check(sorted(matched) == sorted(list(hashes) * copies), "missing source check")
        axiom_reports(log, names)
    passed("16 source and configuration files plus a reconstructed query match recorded hashes")
    passed("9 dependency revisions in the pinned manifest, 82 declarations, no proof holes")
    check(f"Lean (version {VERSION}," in kernel and f"commit {COMMIT}," in kernel,
          "recorded Lean version mismatch")
    check(sorted(re.findall(r" Built (NoHair[\w.]*) ", kernel)) == modules,
          "recorded build list differs from sources")
    module_replay(kernel, modules)
    for marker in ("$ lake clean ", "$ lake build\n", "Build completed successfully",
                   "$ lake env leanchecker --fresh -v NoHair", "replaying NoHair with --fresh",
                   "leanchecker fresh exited 0", "$ lake env leanchecker -v NoHair",
                   "leanchecker per-module exited 0", "AXIOMS 82/82 OK"):
        check(marker in kernel, f"missing kernel record {marker}")
    check("independent sweep exit 0" in ax, "no independent axiom result")
    passed(f"recorded Lean {VERSION} build, fresh kernel replay and {len(modules)} modules")
    passed(f"both recorded axiom sweeps cover all {len(names)} names, only {STANDARD}")
    return hashes, modules, names, query, pins


def live_lean(hashes, modules, names, query, pins):
    """Build only in a disposable copy. Dependency checkout may require network access."""
    for program in ("lean", "lake", "git"):
        check(shutil.which(program), f"install {program} to use --live-lean")
    with tempfile.TemporaryDirectory(prefix="curvature-") as directory:
        work = Path(directory) / "lean"
        shutil.copytree(LEAN, work)
        (work / "Referee.lean").write_bytes(query.encode())

        def run(*cmd):
            print("Running", *cmd, flush=True)
            result = subprocess.run(cmd, cwd=work, env=ENV, text=True, encoding="utf-8",
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"{cmd} failed\n{result.stdout[-4000:]}")
            return result.stdout

        version = run("lean", "--version")
        check(f"version {VERSION}," in version and f"commit {COMMIT}," in version,
              f"unexpected Lean build {version}")
        run("lake", "exe", "cache", "get")
        for package, revision in pins.items():
            value = run("git", "-C", f".lake/packages/{package}", "rev-parse", "HEAD")
            check(value.strip() == revision, f"changed checkout {package}")
        run("lake", "build", "NoHair")
        check("replaying NoHair with --fresh" in run("lake", "env", "leanchecker", "--fresh",
                                                     "-v", "NoHair"), "fresh replay missing")
        module_replay(run("lake", "env", "leanchecker", "-v", "NoHair"), modules)
        axiom_reports(run("lake", "env", "lean", "-DwarningAsError=true", "Referee.lean"), names)
        for name, value in hashes.items():
            check(sha(work / name) == value, f"changed build input {name}")
        passed(f"live Lean {VERSION}, {len(modules)} modules and {len(names)} axiom reports")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live-lean", action="store_true",
                        help="also build a temporary Lean project and replay its kernel checks")
    args = parser.parse_args()
    check_manifest()
    inventory = recorded_lean()
    mathematical_checks()
    if args.live_lean:
        live_lean(*inventory)
    passed("requested checks complete")


if __name__ == "__main__":
    main()
