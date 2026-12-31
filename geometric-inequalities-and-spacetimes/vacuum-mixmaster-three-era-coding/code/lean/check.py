"""Check the recorded transcript by default. replay.sh runs the kernel again."""
from pathlib import Path
import hashlib
import os
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
LIB = Path(os.environ.get("LEAN_PACKAGES", ".lake/packages")).resolve()
MATHLIB = "58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf"
LEAN = "lean"
VERSION = "Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release)"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MODULES = ['Mixmaster']
FILES = [m + ".lean" for m in MODULES] + ["lean-toolchain", "check.py", "replay.sh"]
SOURCES = {m: (ROOT / (m + ".lean")).read_text() for m in MODULES}
DECLS = [pair for src in SOURCES.values() for pair in re.findall(r"^(theorem|def) (\w+) ", src, re.M)]
NAMES = ["Mixmaster." + name for kind, name in DECLS]
COUNT = sum(kind == "theorem" for kind, name in DECLS)
# For each entry retain the entire proof, edit only one subexpression of
# the statement, and require a proof failure on a line of this declaration.
EDITS = [
    ("firstIntegral","(-2*x t*a t)","(2*x t*a t)"),
    ("wallLaw","(B-K)*c","(K-B)*c"),
    ("pairExit","r+g*c*v.2","r+g*c*v.1"),
    ("eightOpen","= 8 ∧","= 7 ∧"),
    ("ixVacuum", "(c t) = 0", "(c t) = 1"),
    ("wallLaw", "l+2*A", "l-2*A"),
    ("eightOpen", "55/100", "155/100"),
    ("frobenius", "C i*n i = 0", "C i*n i = 1"),
    ("firstIntegral", " 0 t", " 1 t"),
    ("invariant", "H t = 0", "H t = 1"),
    ("deletion", "c ≤ 0", "c < 0"),
    ("noUpcross", "¬ 0 <", "0 <"),
    ("displacement", "+ (B-K)", "- (B-K)"),
    ("clock", "(l+2*A)", "(l+A)"),
    ("rotation", "= -r/", "= r/"),
    ("pairExit", "h*(-c)", "h*0"),
    ("tied", "= -r/", "= r/"),
    ("active", "b+d+a*l", "b+d-a*l"),
    ("apart", "55/100", "155/100"),
    ("openCoding", "= 2^m", "= 3^m"),
    ("simpleNormal", "∃ i, n i ≠ 0 ∧", "∃ i, n i = 0 ∧"),
    ("nonOT", "C i ≠ 0", "C i = 0"),
]
def require(ok, message):
    if not ok:
        raise SystemExit(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def generate():
    require(len(NAMES) == len(set(NAMES)) and COUNT == 18 and len(NAMES) == 22, "declaration inventory")
    for m, src in SOURCES.items():
        require(src.count("namespace Mixmaster") == 1 and src.count("end Mixmaster") == 1, m)
        require(not re.search(r"\b(sorry|sorryAx|admit|native_decide|axiom|unsafe|run_tac)\b", src), m)
    require(set(p.stem for p in ROOT.glob("*.lean")) == set(MODULES), "unexpected Lean files")
    require({n for n, _, _ in EDITS} == {n for k, n in DECLS if k == "theorem"},
            "missing mutation")
    require(len(EDITS) == len(set(EDITS)), "duplicate mutation")
    imports = "import Mixmaster\n"
    audit = imports + "".join("#print axioms " + n + "\n" for n in NAMES)
    text = imports + "noncomputable section\nnamespace Mixmaster\n\n"

    statements = text
    ranges = []
    for idx, (name, before, after) in enumerate(EDITS):
        [src] = [s for s in SOURCES.values() if "\ntheorem " + name + " " in s]
        start = src.index("theorem " + name + " ")
        sep = src.index(":= by", start)
        end = src.index("\n\n", sep)
        statement = src[start:sep]
        require(statement.count(before) == 1 and "\ntheorem " not in statement, name + " edit")
        new = statement.replace(before, after).replace("theorem " + name, f"theorem mutant{idx:02}")
        context = "section\n"
        for var in re.findall(r"^variable .*(?:\n  .*)*", src[:start], re.M):
            context += var+"\n"
        text += context
        # Independently typecheck each changed proposition before trying its original proof.
        # The control declaration is P → P with the same binders.
        depth = 0
        for n, ch in enumerate(new):
            if ch in "{([": depth += 1
            if ch in "})]": depth -= 1
            if depth == 0 and ch == ":":
                binders = new[len(f"theorem mutant{idx:02}"):n]
                prop = new[n+1:]
                statements += (context + "example" + binders + ": (" + prop +
                               ") → (" + prop + ") := fun h => h\nend\n")
                break
        else:
            raise SystemExit("missing statement separator " + name)
        lo = (text + new).count("\n") + 1
        text += new + src[sep:end] + "\n\n"
        ranges.append((lo, text.count("\n") - 1))
        text += "end\n\n"
    return audit, text + "end Mixmaster\n", statements + "end Mixmaster\n", ranges


def preamble(audit, mutants, statements):
    result = [VERSION, "mathlib=" + MATHLIB]
    result += [digest((ROOT / f).read_bytes()) + "  " + f for f in FILES]
    result += [digest(audit.encode()) + "  Audit.lean", digest(mutants.encode()) + "  Mutants.lean"]
    result += [digest(statements.encode()) + "  Controls.lean"]
    result += ["COMPILED lean -j2 -DwarningAsError=true " + m + ".lean" for m in MODULES]
    result += [f"TYPECHECKED {len(EDITS)} mutation controls"]
    return "\n".join(result) + "\n"


def verify_axioms(report):
    rows = report.strip().splitlines()
    require(len(rows) == len(NAMES), "incomplete axiom transcript")
    for name, row in zip(NAMES, rows):
        m = re.fullmatch(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", row)
        require(m and m[1] == name, "missing " + name + " in " + row)
        require(set(filter(None, (m[2] or "").split(", "))) <= ALLOWED, "unexpected dependency " + row)


def verify_failures(report, ranges):
    pattern = r"^Mutants\.lean:(\d+):\d+: error(?:\([^)]+\))?: (.*)$"
    errors = re.findall(pattern, report, re.M)
    valid = ("ring failed", "linarith failed", "unsolved goals", "Type mismatch",
             "Application type mismatch", "Tactic ", "tactic failed", "Failed to close",
             "mod_cast has type", "linear_combination failed", "failed to prove", "failed to close",
             "omega could not prove", "not a positivity goal", "'change' tactic failed")
    for line, msg in errors:
        require(any(lo <= int(line) <= hi for lo, hi in ranges), f"non-proof failure {line} {msg}")
        require(msg.startswith(valid), f"unexpected diagnostic {line} {msg}")
    for (name, before, after), (lo, hi) in zip(EDITS, ranges):
        require(any(lo <= int(n) <= hi for n, _ in errors), f"surviving mutant {name} lines {lo}..{hi}")


def summary(ranges):
    rows = [f"REJECTED {name} lines={lo}..{hi} | {before} -> {after}"
            for (name, before, after), (lo, hi) in zip(EDITS, ranges)]
    rows.append(f"PASS Lean 4.37.1 theorems={COUNT} declarations={len(NAMES)} mutations={len(EDITS)}")
    return "\n".join(rows) + "\n"


def local(live=False):
    audit, mutants, statements, ranges = generate()
    report = (subprocess.check_output(["sh", "replay.sh"], cwd=ROOT, timeout=1200).decode()
              if live else (ROOT / "remote.log").read_text())
    prefix = preamble(audit, mutants, statements)
    require(report.startswith(prefix), "Lean transcript/source mismatch")
    ax, sep, rest = report[len(prefix):].partition("BEGIN MUTATION DIAGNOSTICS\n")
    require(sep, "no mutations")
    verify_axioms(ax)
    errs, sep, tail = rest.partition("END MUTATION DIAGNOSTICS\n")
    require(sep and tail == summary(ranges), "incorrect summary")
    verify_failures(errs, ranges)
    print("Live" if live else "Recorded", "Lean transcript verified.", tail.splitlines()[-1])


def remote():
    require(subprocess.check_output([LEAN, "--version"], text=True).strip() == VERSION, "Lean version")
    require(subprocess.check_output(["git", "-C", str(LIB/"mathlib"), "rev-parse", "HEAD"],
                                    text=True).strip() == MATHLIB, "mathlib revision")
    audit, mutants, statements, ranges = generate()
    # Read precompiled dependencies from the specified package directory. Fresh module output and
    # generated audit sources stay in an isolated subdirectory of ROOT.
    with tempfile.TemporaryDirectory(dir=ROOT) as folder:
        tmp = Path(folder)
        deps = sorted(LIB.glob("*/.lake/build/lib/lean"))
        env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, [tmp] + deps)), TMPDIR=str(tmp))

        def run(*args, expected=0):
            p = subprocess.run([LEAN, "-j2", *args], env=env, cwd=tmp, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
            require(p.returncode == expected, str(args) + "\n" + p.stdout)
            return p.stdout

        for m, source in SOURCES.items():
            (tmp / (m + ".lean")).write_text(source)
            out = run("-DwarningAsError=true", "-o", m + ".olean", m + ".lean")
            require(not out.strip(), m + " unexpected output " + out)
        (tmp / "Controls.lean").write_text(statements)
        run("Controls.lean")
        print(preamble(audit, mutants, statements), end="")
        (tmp / "Audit.lean").write_text(audit)
        ax = run("-DwarningAsError=true", "Audit.lean")
        print(ax, end="")
        verify_axioms(ax)
        (tmp / "Mutants.lean").write_text(mutants)
        diagnostics = run("-DmaxErrors=512", "Mutants.lean", expected=1)
        print("BEGIN MUTATION DIAGNOSTICS")
        print(diagnostics, end="")
        print("END MUTATION DIAGNOSTICS")
        verify_failures(diagnostics, ranges)
        print(summary(ranges), end="")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        local()
    elif sys.argv[1:] == ["--live"]:
        local(True)
    elif sys.argv[1:] == ["--remote"]:
        remote()
    else:
        raise SystemExit("usage: python3 -B check.py [--live]")
