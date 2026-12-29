#!/usr/bin/env python3
"""Compile independently mutated sources in a temporary project subdirectory."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tempfile

CASES = [
    ("Angular", "- 8*a*t*u", "+ 8*a*t*u"),
    ("Radial", "-q*t^2*(1-x^2)^2", "+q*t^2*(1-x^2)^2"),
    ("Horizon", "↑(F'' a q 1/2-L) + ↑(6*R*t)", "↑(F'' a q 1/2-L) + ↑(5*R*t)"),
    ("Endpoints", "p.df 0 = -n.df 0", "p.df 0 = n.df 0"),
    ("Profile", "3*Tx' R t x + ↑(F''", "2*Tx' R t x + ↑(F''"),
    ("Profile", "w.f x / ↑(F a q x) / w.E x", "w.f x * ↑(F a q x) / w.E x"),
    ("Scalar", "(β'-β)*W.c", "(β'+β)*W.c"),
    ("Reduction", "8*(G j.opp).a*j.w", "7*(G j.opp).a*j.w"),
    ("SpinFlow", "2*j.b*j.out₁ r k", "3*j.b*j.out₁ r k"),
    ("LemmaS", "m j s * (P j s).c", "-m j s * (P j s).c"),
    ("LemmaS", "(-v*A.a+u*A.c)", "(v*A.a+u*A.c)"),
    ("Projection", "inner ℂ (e.basis i) (vMinus x) = signedValue",
     "inner ℂ (e.basis i) (vPlus x) = signedValue"),
    ("Pointwise", "(sliceL2 μ (vMinus t)) i", "(sliceL2 μ (vPlus t)) i"),
]


def mutant(i):
    module, old, new = CASES[i]
    text = Path(__file__).resolve().with_name("KerrAdS").joinpath(module + ".lean").read_text()
    if text.count(old) != 1:
        raise ValueError(f"{module} mutation target count {text.count(old)}")
    name = f"Bad{i:02}{module}.lean"
    source = text.replace(old, new)
    key = sha256(source.encode()).hexdigest()
    return name, source, f"CASE {i:02} {module} {key} {old!r} -> {new!r}"


def compile_one(i):
    name, src, record = mutant(i)
    with tempfile.TemporaryDirectory(dir=".") as scratch:
        path = Path(scratch, name)
        path.write_text(src)
        cmd = ["lean", str(path)]
        run = subprocess.run(cmd, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, timeout=180)
        errors = re.findall(re.escape(str(path)) + r":(\d+:\d+): error[^:]*: (.*)", run.stdout)
        if run.returncode != 1 or not errors or re.search(
            r"(?i)unknown (module|identifier|constant)|failed to open|unexpected token|"
            r"invalid import|sorry|timeout|maximum recursion|stack overflow", run.stdout
        ):
            raise RuntimeError(record + "\n" + run.stdout[:1000])
        loc, description = errors[0]
        return f"{record}\nREJECT {name}:{loc} exit=1 diagnostics={len(errors)} {description}"


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=1) as pool:
        for report in pool.map(compile_one, range(len(CASES))):
            print(report, flush=True)

