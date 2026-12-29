if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Deterministic file inventory, manuscript checks, and 4D metric contractions."""
import argparse
import ast
import hashlib
from itertools import product
from pathlib import Path
import re
import sys


def inventory(root):
    root = Path(root).resolve(strict=True)
    records = []
    for path in sorted(root.rglob("*"), key=lambda p: p.relative_to(root).as_posix()):
        rel = path.relative_to(root)
        if rel.parts[0] in {".build", ".git"}:
            continue
        if path.is_symlink() or any(c in str(rel) for c in "\r\n\\"):
            raise ValueError(f"Unsafe manifest path {rel}")
        if path.is_dir() or rel.as_posix() == "SHA256SUMS":
            continue
        if not path.is_file():
            raise ValueError(f"Non-regular file {rel}")
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        records.append(f"{digest}  {rel.as_posix()}\n")
    if not records:
        raise ValueError("Empty inventory")
    return "".join(records).encode()


def generate(root):
    target = Path(root) / "SHA256SUMS"
    expected = inventory(root)
    if target.exists() and target.stat().st_nlink != 1:
        raise ValueError("Linked manifest")
    target.write_bytes(expected)


def verify(root):
    expected = inventory(root)
    if (Path(root) / "SHA256SUMS").read_bytes() != expected:
        raise ValueError("SHA256SUMS mismatch or incomplete inventory")
    return expected.count(b"\n")


def lint_manuscript(text, *, python=False):
    """Report hygiene errors for plain, TeX, Markdown, or Python source."""
    errors = ["optimized interpreter"] if sys.flags.optimize else []
    authors = []
    if python:
        try:
            tree = ast.parse(text)
        except SyntaxError as exc:
            return [str(exc)]
        for node in ast.walk(tree):
            if isinstance(node, (ast.Assign, ast.AnnAssign)):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                if any(isinstance(t, ast.Name) and t.id == "__author__" for t in targets):
                    value = node.value
                    authors.append(value.value if isinstance(value, ast.Constant) else None)
            if isinstance(node, ast.Assert):
                errors.append(f"removable assertion at line {node.lineno}")
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                text += "\n" + node.value
    authors.extend(re.findall(r"\\author\s*\{([^}]*)\}", text))
    authors.extend(x.strip() for x in re.findall(
        r"(?im)^\s*(?:[#*]+\s*)?(?:authors?\s*:|by\s+)\s*\**([^\n]*)$", text))
    if authors != ["Jannik Schilling"]:
        errors.append("expected sole author Jannik Schilling")
    for label, pattern in [
        ("optimization flag", r"(?<!\w)-O(?:O|\d+|fast|g|s|z)?(?!\w)"),
        ("digest", r"[0-9a-f]{64}"),
        ("milestone", r"\b(?:M|K|GEN)\d+[a-z]?\b"),
        ("compiler or cloud", r"\b(?:clang(?:\+\+)?|gcc|g\+\+|Apple LLVM|"
         r"compiler version|vCPUs?|x86_64|arm64)(?!\w)"),
    ]:
        if re.search(pattern, text, re.I):
            errors.append(label)
    return errors


def _metric(metric, coords):
    import sympy as sp
    g = sp.Matrix(metric)
    if g.shape != (4, 4) or len(coords) != 4 or g != g.T:
        raise ValueError("Expected symmetric 4D metric")
    return g, g.inv()


def christoffel(metric, coords):
    import sympy as sp
    g, inv = _metric(metric, coords)
    def dg(i, j, k):
        return g[i, j].diff(coords[k])
    values = [sp.simplify(sum(inv[a, d] * (dg(d, c, b) + dg(d, b, c) - dg(b, c, d))
                              for d in range(4)) / 2)
              for a, b, c in product(range(4), repeat=3)]
    return sp.Array(values, (4, 4, 4))


def riemann(metric, coords):
    """R^a_bcd with +d_c Gamma^a_db."""
    import sympy as sp
    conn = christoffel(metric, coords)
    def term(a, b, c, d):
        return conn[a, d, b].diff(coords[c]) + sum(
            conn[a, c, e] * conn[e, d, b] for e in range(4))
    return sp.Array([sp.simplify(term(a, b, c, d) - term(a, b, d, c))
                     for a, b, c, d in product(range(4), repeat=4)], (4,) * 4)


def _contract(R):
    import sympy as sp
    return sp.Matrix(4, 4, lambda b, d: sp.simplify(sum(R[a, b, a, d] for a in range(4))))


def ricci(metric, coords):
    return _contract(riemann(metric, coords))


def einstein(metric, coords):
    g, inv = _metric(metric, coords)
    r = ricci(g, coords)
    return (r - g * (inv * r).trace() / 2).applyfunc(lambda x: x.simplify())


def weyl_scalars(metric, coords, tetrad):
    """Return Psi0,...,Psi4 for contravariant (l,n,m,mbar), signature -+++."""
    import sympy as sp
    g, inv = _metric(metric, coords)
    frame = sp.Matrix(tetrad)
    gram = sp.Matrix([[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
    if (frame * g * frame.T - gram).applyfunc(sp.simplify) != sp.zeros(4):
        raise ValueError("Invalid null frame")
    R = riemann(g, coords)
    r = _contract(R)
    scalar = sp.simplify((inv * r).trace())
    def weyl(a, b, c, d):
        return (sum(g[a, i] * R[i, b, c, d] for i in range(4))
                - (g[a, c]*r[d, b] - g[a, d]*r[c, b]
                   - g[b, c]*r[d, a] + g[b, d]*r[c, a]) / 2
                + scalar * (g[a, c]*g[d, b] - g[a, d]*g[c, b]) / 6)
    def psi(indices):
        total = 0
        for abcd in product(range(4), repeat=4):
            factor = sp.prod(frame[u, v] for u, v in zip(indices, abcd))
            if factor != 0:
                total -= factor * weyl(*abcd)
        return sp.simplify(total)
    return tuple(map(psi, [(0,2,0,2), (0,1,0,2), (0,2,3,1), (0,1,3,1), (1,3,1,3)]))


if __name__ == "__main__":
    if sys.flags.optimize:
        sys.exit("Run verification with an unoptimized interpreter")
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["generate", "verify", "lint"])
    parser.add_argument("path", nargs="?", type=Path, default=Path.cwd())
    args = parser.parse_args()
    if args.action == "lint":
        problems = lint_manuscript(args.path.read_text(), python=args.path.suffix == ".py")
        if problems:
            sys.exit("\n".join(problems))
        print("PASS")
    else:
        if args.action == "generate":
            generate(args.path)
        print(f"PASS {verify(args.path)} files")
