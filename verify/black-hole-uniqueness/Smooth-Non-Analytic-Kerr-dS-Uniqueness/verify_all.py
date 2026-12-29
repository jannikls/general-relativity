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
REPLAY_SHA256 = "963f304a66c86fa5504337e67c018375099d7b63542e1182d717bb505e6b3453"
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
        ("frame_metrics.py", "numeric_replay.log", ("140",)),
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
    """Match the full source inventory against the shipped axiom queries."""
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
          sum(n.startswith("NoHair.Geometry.") for n in names) == 38, "unexpected declaration list")
    check(len(hashes) == 16 and len(modules) == 12, "incomplete Lean source inventory")
    imports, pending = set(), ["NoHair"]
    while pending:
        module = pending.pop()
        if module not in imports:
            imports.add(module)
            pending.extend(modules[module])
    check(imports == set(modules), "unreachable local module")
    listed = (LEAN / "CheckAxioms.lean").read_text(encoding="utf-8")
    query_names = re.findall(r"^#print axioms (\S+)$", listed, re.M)
    check(sorted(query_names) == names, "source queries do not cover the declaration list")
    check((LEAN / "lean-toolchain").read_text().strip() == f"leanprover/lean4:v{VERSION}",
          "unexpected toolchain")
    packages = json.loads((LEAN / "lake-manifest.json").read_bytes())["packages"]
    pins = {p["name"]: p["rev"] for p in packages}
    check(len(pins) == len(packages) == 9 and all(re.fullmatch(r"[a-f0-9]{40}", rev)
          for rev in pins.values()) and pins["mathlib"] == "58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf",
          "unexpected dependency revisions")
    return hashes, sorted(modules), query_names, pins


def axiom_reports(log, names):
    reports = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", log, re.M)
    check(reports == [(name, STANDARD) for name in names] and
          log.count("depends on axioms:") == len(names), "nonstandard or incomplete axiom reports")
    check(not re.search(r"warning:|error:|sorryAx", log, re.I), "Lean diagnostic")


def module_replay(log, modules):
    check(sorted(re.findall(r"^replaying (\S+)$", log, re.M)) == modules,
          "per-module replay list differs from sources")


def commands(pins):
    return ["lean --version", "lake --version",
            *(f"git -C .lake/packages/{name} rev-parse HEAD" for name in sorted(pins)),
            "lake clean curvature", "lake build NoHair",
            "lake env lean -DwarningAsError=true CheckAxioms.lean",
            "lake env leanchecker -v NoHair", "lake env leanchecker --fresh -v NoHair"]


def check_replay(outputs, modules, names, pins):
    check(list(outputs) == commands(pins), "Lean replay command sequence changed")
    version = outputs["lean --version"]
    check(f"Lean (version {VERSION}," in version and f"commit {COMMIT}," in version and
          f"Lean version {VERSION}" in outputs["lake --version"], "unexpected toolchain")
    for package, revision in pins.items():
        check(outputs[f"git -C .lake/packages/{package} rev-parse HEAD"] == revision,
              f"changed checkout {package}")
    build = outputs["lake build NoHair"]
    check("Build completed successfully" in build and
          sorted(re.findall(r" Built (NoHair[\w.]*) ", build)) == modules,
          "Lean build differs from module inventory")
    axiom_reports(outputs["lake env lean -DwarningAsError=true CheckAxioms.lean"], names)
    module_replay(outputs["lake env leanchecker -v NoHair"], modules)
    check(outputs["lake env leanchecker --fresh -v NoHair"] == "replaying NoHair with --fresh",
          "fresh kernel replay missing")
    check(not re.search(r"warning:|error:|sorryAx", "\n".join(outputs.values()), re.I),
          "Lean diagnostic")


def replay_text(outputs, hashes):
    """Portable transcript of successful commands with their complete output."""
    lines = ["SHA256 of Lean sources and configuration",
             *(f"{value}  {name}" for name, value in sorted(hashes.items()))]
    for cmd, output in outputs.items():
        lines.append("$ " + cmd)
        if output:
            lines.append(output)
        lines.append("exit 0")
    lines.append("SHA256 unchanged for all 16 inputs")
    return "\n".join(lines) + "\n"


def recorded_lean():
    hashes, modules, names, pins = sources()
    log = EVIDENCE / "lean-replay.log"
    check(sha(log) == REPLAY_SHA256, "changed Lean transcript")
    text = log.read_text(encoding="utf-8")
    outputs = {}
    for part in text.split("\n$ ")[1:]:
        cmd, body = part.split("\n", 1)
        outputs[cmd] = body.split("exit 0", 1)[0].rstrip()
    check(text == replay_text(outputs, hashes), "Lean source hash or command status mismatch")
    check_replay(outputs, modules, names, pins)
    passed("16 Lean source and configuration hashes, 9 pinned revisions")
    passed(f"recorded Lean {VERSION} build, {len(modules)} modules and fresh kernel replay")
    passed(f"all {len(names)} recorded axiom reports match the sources, only {STANDARD}")
    return hashes, modules, names, pins


def live_lean(hashes, modules, names, pins, destination=None):
    """Build and replay in a disposable copy with pinned dependencies."""
    for program in ("lean", "lake", "git"):
        check(shutil.which(program), f"install {program} to use --live-lean")
    with tempfile.TemporaryDirectory(prefix="curvature-") as directory:
        work = Path(directory) / "lean"
        shutil.copytree(LEAN, work)
        env = dict(ENV, LEAN_NUM_THREADS="1", MATHLIB_CACHE_PARALLEL_MAX="2",
                   MATHLIB_NO_CACHE_ON_UPDATE="1")

        def run(*cmd):
            print("Running", *cmd, flush=True)
            result = subprocess.run(cmd, cwd=work, env=env, encoding="utf-8",
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"{cmd} failed\n{result.stdout[-4000:]}")
            return result.stdout.rstrip()

        # Fetch only the committed snapshots, including the transitive dependencies.
        packages = json.loads((work / "lake-manifest.json").read_bytes())["packages"]
        for p in packages:
            folder = f".lake/packages/{p['name']}"
            run("git", "init", "-q", folder)
            run("git", "-C", folder, "remote", "add", "origin", p["url"])
            run("git", "-C", folder, "fetch", "--depth=1", "--no-tags", "origin", p["rev"])
            run("git", "-C", folder, "checkout", "-q", "--detach", "FETCH_HEAD")
        run("lake", "exe", "cache", "get", "NoHair")
        outputs = {cmd: run(*cmd.split()) for cmd in commands(pins)}
        check_replay(outputs, modules, names, pins)
        for name, value in hashes.items():
            check(sha(work / name) == value, f"changed build input {name}")
        if destination is not None:
            with destination.open("x", encoding="utf-8", newline="\n") as out:
                out.write(replay_text(outputs, hashes))
        passed(f"live Lean {VERSION}, {len(modules)} modules, fresh kernel replay and "
               f"{len(names)} axiom reports")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live-lean", action="store_true",
                        help="also build a temporary Lean project and replay its kernel checks")
    parser.add_argument("--lean-only", action="store_true",
                        help="skip the numerical and symbolic Python programs")
    parser.add_argument("--save-lean-log", type=Path, metavar="FILE",
                        help="write the successful live transcript to a new file")
    args = parser.parse_args()
    if args.save_lean_log and not args.live_lean:
        parser.error("--save-lean-log requires --live-lean")
    if args.save_lean_log and args.save_lean_log.exists():
        parser.error("--save-lean-log requires a new file")
    check_manifest()
    inventory = recorded_lean()
    if not args.lean_only:
        mathematical_checks()
    if args.live_lean:
        live_lean(*inventory, destination=args.save_lean_log)
    passed("requested checks complete")


if __name__ == "__main__":
    main()
