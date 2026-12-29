"""Independent solver and comparisons. See README.md for optional recalculation."""
import os
import sys

sys.dont_write_bytecode = True
os.environ.update(
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    GRPROOF_LOCAL_MAX_THREADS="2",
    MODAL_PROFILE="personal",
    PYTHONDONTWRITEBYTECODE="1",
    VECLIB_MAXIMUM_THREADS="1",
    MKL_NUM_THREADS="1",
)
import argparse
import csv
import json
import subprocess
import tempfile
from pathlib import Path

import flint
from mpmath import mp

from kernel import dataset, generate
from paper_check import extract
from response import solve
from waves import rows

import hashlib
from flint import acb, arb
ROOT = Path(__file__).resolve().parent
T = ROOT.parent
def ensure(ok, *args):
    if not ok:
        raise ArithmeticError(*args)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def lines(f):
    return [json.loads(x) for x in f.read_text().splitlines()]


def manifest(d, name="SHA256SUMS"):
    pairs = [s.split("  ", 1) for s in (d / name).read_text().splitlines()]
    result = {k: v for v, k in pairs}
    ensure(len(result) == len(pairs), "duplicate file")
    return result


def box(pair, places=34):
    x, y = pair
    ensure(isinstance(x, int) and isinstance(y, int) and x <= y, "bad endpoints")
    return arb(x).union(arb(y)) / 10**places


def rect(rec, key, d=34):
    return acb(*[box(z, d) for z in rec[key][:2]])


def check_boxes(rec):
    w = rect(rec, "w")
    for key, value in rec.items():
        if not isinstance(value, list):
            continue
        z = rect(rec, key)
        ensure(abs(z).overlaps(box(value[2])), "modulus", rec["spin"], key)
        if value[3] is not None:
            ensure(z.arg().overlaps(box(value[3])), "argument", rec["spin"], key)
        if "_psi_" in key:
            rh = rect(rec, key.replace("_psi_", "_"))
            ensure((w * w * z).overlaps(8 * rh), "conversion", key)
        if key.endswith("_total"):
            ensure(
                (rect(rec, key[:-5] + "dir") + rect(rec, key[:-5] + "mix")).overlaps(z),
                "polarization",
                key,
            )


def intervals():
    flint.ctx.dps = 120
    data = lines(T / 'spins.jsonl')
    for folder in ('extra','points','targets','curve','phase','refine'):
        for p in (T / 'records' / folder).glob('*.jsonl'):
            data.extend(lines(p))
    ensure(len(data)==189, 'point inventory')
    for v in data:
        check_boxes(v)
    print("PASS interval identities for 189 records")

flint.ctx.threads = 1
mp.dps = 200
spins = ["-.5", "0", ".7", ".8", ".95", ".999999", ".999999999999"]
primary = ["w", "Y_dir", "S_dir", "Y_total", "S_total"]


def pretty(x, n=7):
    return mp.nstr(x, n)


def z(r, key):
    return mp.mpc(*r[key])


def target(r, key, d=34):
    return mp.mpc(*[mp.mpf(x + y) / 2 / 10**d for x, y in r[key][:2]])


def inside(x, c, d=34):
    return all(lo <= t * 10**d <= hi for t, (lo, hi) in zip([x.real, x.imag, abs(x), mp.arg(x)], c))


def gap(x, y):
    return max(abs(x.real - y.real), abs(x.imag - y.imag))


def levels(s):
    return [1, 2, 3] if s == "0" else [1, 2]


def all_jobs():
    for s in spins:
        for i in levels(s):
            yield s, i, False
            if s in ("0", ".95") and i == 1:
                yield s, i, True


def get(runs, s, i, ctrl=False):
    return next(v for v in runs if (v["spin"], v["level"], "control" in v) == (s, i, ctrl))


def rebuild(saved):
    fresh = []
    with tempfile.TemporaryDirectory() as wd:
        for s, i, ctrl in all_jobs():
            path = Path(wd) / "kernel.json"
            if not ctrl:
                generate(s, i, path)
            r = solve(path, controls=ctrl, progress=True)
            test = get(saved, s, i, ctrl)
            change = max(abs(z(r, key) - z(test, key)) for key in primary)
            ensure(change < mp.mpf("1e-52"), "rebuild drift", s, i, ctrl, change)
            print("regenerated", s, i, ctrl, "max complex difference", pretty(change), flush=True)
            fresh.append(r)
    return fresh


def pdfs():
    with tempfile.TemporaryDirectory() as wd:
        checks = manifest(T, "PDFS.sha256")
        additional = {
            "2609.28953v2.pdf": (
                "d25eb35ad9a2134dddaaa8ec96ae36841754a6166e84961c001fa05e0ad21cbb",
                ["Kerr spheroidal"],
            ),
            "2610.27048v3.pdf": (
                "87bfb11f7d65ba9e5a57e05a32bb4dca561dcff9acc8421f427e3538774f1e5c",
                [
                    "Table S1.",
                    "0.15347838",
                    "0.06810072",
                    "0.27414535",
                    "0.08354790",
                    "0.12070856",
                    "0.10318916",
                ],
            ),
            "2612.25303v1.pdf": (
                "e9df4efe5ea38704112bfb1e885a2752e19db57cd8a3e6ef8b0a847c11934d6a",
                ["Tabs. II and III of Ref. [73]", "0.92)"],
            ),
        }
        checks.update({n: digest for n, (digest, _) in additional.items()})
        for name, digest in checks.items():
            f = Path(wd) / name
            ident = name[:-4]
            if ident == "2612.07949":
                ident += "v2"
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "2",
                    "--max-time",
                    "60",
                    "https://arxiv.org/pdf/" + ident,
                    "-o",
                    str(f),
                ],
                check=True,
            )
            ensure(sha(f) == digest, "PDF changed", name)
            if name.startswith("2410.14529"):
                ensure(extract(f) == (ROOT / "digitized.csv").read_text(), "PDF vector extraction")
            if name in additional:
                pdf_text = subprocess.check_output(["pdftotext", "-layout", str(f), "-"]).decode()
                ensure(
                    all(word in pdf_text for word in additional[name][1]), "comparison source", name
                )
                print("Independent comparison PDF", name, "hash and anchors verified")
        print(
            "Live PDF check passed for twelve reference PDFs, vector paths and four fit rows"
        )


def check_radial(r):
    # Test the conjugation against the original Teukolsky equation, independent
    # logarithmic derivatives at a generic ordinary point. Both spin signs.
    flint.ctx.dps = 110
    a = mp.mpf(r["spin"])
    b = mp.sqrt(1 - a * a)
    for s, ratio in [(2, 1), (-2, 2)]:
        w = ratio * z(r, "w")
        m = 2 * ratio
        E = mp.mpc("3.4321", "0.16")
        P = 1j * ((1 + b) * w - m * a / 2) / b
        d = mp.mpf("0.375")
        u = mp.mpf("0.3125")
        L = 2 * b / (d * (1 - u))
        x = L + 1 - b
        de = x * x - 2 * x + a * a
        K = (x * x + a * a) * w - a * m
        lam = E - 2 - s + (a * w) ** 2 - 2 * a * m * w
        W = 1j * w
        f = W + (2 * W - 1) / L - 2 * b * P / de - 2 * s * (x - 1) / de
        fp = (
            -(2 * W - 1) / L**2
            + 4 * b * P * (x - 1) / de**2
            - 2 * s / de
            + 4 * s * (x - 1) ** 2 / de**2
        )
        du = 2 * b / d / L**2
        pot = (K**2 - 2j * s * (x - 1) * K) / de + 4j * s * w * x - lam
        expected = [
            de * du**2,
            du * (de * (2 * f - 2 / L) + 2 * (s + 1) * (x - 1)),
            de * (fp + f * f) + 2 * (s + 1) * (x - 1) * f + pot,
        ]

        def toac(v):
            return flint.acb(str(v.real), str(v.imag))

        co = rows(flint.arb(r["spin"]), toac(w), toac(E), s, flint.arb(".375"))
        c = [mp.mpc(*[t.str(106, radius=False) for t in (v.real, v.imag)]) for v in co]
        observed = [mp.polyval(c[l:h][::-1], u) for l, h in [(0, 4), (4, 7), (7, 9)]]
        ensure(
            max(abs(x - y) for x, y in zip(expected, observed)) < mp.mpf("1e-88"),
            "radial conjugation",
            a,
            s,
        )


def solver_checks(runs):
    ensure(len(runs) == len(list(all_jobs())), "incorrect run count")
    pts = {mp.mpf(v["spin"]): v for v in lines(T / "spins.jsonl")}
    ext = {r["k"]: r for r in lines(T / "records/confinement/parent.jsonl")}
    singular = {r["k"]: r for r in lines(T / "records/leading/1.jsonl")}
    for s, i, ctrl in all_jobs():
        r = get(runs, s, i, ctrl)
        dp, o, n, q, size, k, ns = dataset(s, i)
        ensure(
            (r["dps"], r["order"], r["depth"], r["q"], r["size"], r["count"])
            == (dp, o, n, q, size, k if s != "0" else 1),
            "settings",
            s,
            i,
        )
        for key in ["eigen_res", "parent_delta", "degree_check", "null_error", "pole_max"]:
            ensure(mp.mpf(r[key]) < mp.mpf("1e-45"), "diagnostic", s, i, key, r[key])
    for key in [
        "eigen_res",
        "parent_delta",
        "degree_check",
        "null_error",
        "pole_max",
        "end_dir",
        "end_total",
    ]:
        print("max", key, pretty(max(mp.mpf(r[key]) for r in runs)))
    for s in spins:
        a = mp.mpf(s)
        lo, hi = [get(runs, s, i) for i in levels(s)[-2:]]
        check_radial(hi)
        keys = primary + (["S5_dir", "S5_total", "S6_dir", "S6_total"] if a else [])
        change = max(abs(z(lo, h) - z(hi, h)) for h in keys)
        print(
            "chi",
            s,
            "dps",
            lo["dps"],
            hi["dps"],
            "panels",
            hi["panels"],
            "max refinement change",
            pretty(change),
        )
        ensure(change < mp.mpf("1e-51"), "refinement", s, change)
        for h in primary:
            print(" ", h, pretty(z(hi, h), 55))
        if a < mp.mpf(".999"):
            new = (
                lines(
                    T / "records" / ("points" if a else "extra") / (str(a if a else 0) + ".jsonl")
                )[0]
                if a >= 0
                else None
            )
            vals = {"w": z(hi, "w")}
            for key in ["S", "Y"] + (["S5", "S6"] if a else []):
                d, t = [z(hi, key + "_" + tag) for tag in ("dir", "total")]
                for tag, value in [("dir", d), ("mix", t - d), ("total", t)]:
                    vals[key + "_" + tag] = value
                    vals[key + "_psi_" + tag] = 8 * value / vals["w"] ** 2
            n = 0
            for record in [pts[a], new] if new else [pts[a]]:
                for key, val in vals.items():
                    if key in record:
                        ensure(inside(val, record[key]), "outside", s, key)
                        n += 4
            print("  contained in", n, "target intervals (Cartesian and polar)")
        else:
            k = 6 if s == ".999999" else 12
            finite = lines(T / f"records/finite/{k}-96-19-48.jsonl")[0]
            b = mp.sqrt(1 - a * a)
            P = 2 * (1 - z(hi, "w")) / b
            ensure(inside(P, ext[k]["P"], 20), "scaled frequency", s)
            L = target(singular[k], "Y_total", 30)
            ky = abs(z(hi, "Y_total") - L - mp.mpc(".10340", "-.00506")) / b
            ks = (
                abs(
                    z(hi, "S_total")
                    - target(singular[k], "S_total", 30)
                    - mp.mpc(".10526", "-.00498")
                )
                / b
            )
            ensure(max(ky, ks) < 2, "K test")
            print(
                "  scaled P inside, |P-P*|",
                pretty(abs(P - target(singular[k], "Pstar", 30))),
                "K Y,S",
                pretty(ky),
                pretty(ks),
            )
            outside = [key for key in primary if not inside(z(hi, key), finite[key], 25)]
            print("  outside n=96 finite boxes", outside)
            ensure(outside == ([] if k == 6 else primary[1:]), "scope of finite enclosure", k)
            if k == 12:
                y = finite["Y_total"][0]
                print(
                    "  Y total real excess over upper endpoint, units of finite interval width",
                    pretty((mp.re(z(hi, "Y_total")) * 10**25 - y[1]) / (y[1] - y[0]), 12),
                )
            for path in sorted((T / "records/charts").glob(f"{k}-*.jsonl")):
                c = lines(path)[0]
                delta = max(abs(z(c, h) - z(hi, h)) for h in primary[1:])
                print(" ", path.stem, "max complex amplitude difference", pretty(delta, 10))
                ensure(
                    delta < mp.mpf({64: "2e-8", 96: "1e-19", 112: "1e-19"}[c["n"]]),
                    "finite discrepancies",
                    k,
                    c["n"],
                )
    print("All radial pullbacks, source diagnostics and numerical convergence tests passed")
    for s in ("0", ".95"):
        orig = get(runs, s, 1)
        wrong = get(runs, s, 1, True)
        for basis in ["Y", "S"]:
            direct = z(orig, basis + "_dir")
            total = z(orig, basis + "_total")
            rev = z(wrong, basis + "_dir")
            odd = z(wrong, basis + "_total")
            ensure(
                abs(direct + rev) < mp.mpf("1e-53")
                and abs(odd - (2 * direct - total)) < mp.mpf("1e-53"),
                "mutants",
            )
            ensure(abs(rev - direct) > 0.18 and abs(odd - total) > 0.03, "control separation")
            print(
                "control",
                s,
                basis,
                "negated direct error",
                pretty(abs(rev - direct)),
                "eta=-1 vs eta=+1 error",
                pretty(abs(odd - total)),
            )
    even = get(runs, "0", 3)
    odd = get(runs, "0", 1, True)
    check = [
        (z(even, "Y_total"), ".15347838", "-.06810072"),
        (2 * z(even, "Y_dir"), ".27414535", "-.08354790"),
        (z(odd, "Y_total"), ".12070856", "-.10318916"),
    ]
    for v, m, p in check:
        ensure(
            max(abs(abs(v) - mp.mpf(m)), abs(mp.arg(v) - mp.mpf(p))) < mp.mpf("5e-9"), "Chen-Xie", v
        )
    for x, ref in [
        (z(even, "Y_dir"), mp.mpc(".861400", ".347958")),
        (z(even, "Y_total") - z(even, "Y_dir"), mp.mpc(".096965", ".056497")),
    ]:
        ensure(gap(x / z(even, "w") ** 2, ref) < mp.mpf("5e-7"), "Bourg")
    print(
        "Chen-Xie Table S1 even/even, even/odd, odd/odd and both Bourg Table I entries pass printed rounding"
    )


def literature(runs):
    def read(f):
        with f.open() as stream:
            return list(csv.DictReader(stream))

    data = [{k: mp.mpf(v) for k, v in row.items()} for row in read(ROOT / "digitized.csv")]
    ensure([r["chi"] for r in data] == [mp.mpf(k) / 20 for k in range(20)], "spin scale")
    for suffix in ["abs", "arg"]:
        for color in ["blue", "green"]:
            field = color + "_" + suffix
            err = max(
                abs(r[field] - mp.mpf(old[field])) for r, old in zip(data, read(T / "fig3.csv"))
            )
            ensure(err < mp.mpf("2e-10"), "Fig 3", field)
            fit = "TableII" if suffix == "abs" else "TableIII"
            rms = mp.sqrt(sum((r[field] - r[fit]) ** 2 for r in data) / 20)
            print(fit, color, "RMS", pretty(rms))
        delta = [abs(r["black_" + suffix] - r["blue_" + suffix]) for r in data]
        outlier = delta.pop(16)
        print("black vs blue", suffix, "19 point max", pretty(max(delta)), "0.8", pretty(outlier))
        ensure(max(delta) < mp.mpf("2e-9") and outlier > mp.mpf("8e-9"), "black curve")
    pts = {mp.mpf(v["spin"]): v for v in lines(T / "spins.jsonl")}
    for color, basis in [("green", "Y"), ("blue", "S")]:
        for suffix, obs in [("abs", abs), ("arg", mp.arg)]:
            err = max(
                abs(r[color + "_" + suffix] - obs(target(pts[r["chi"]], basis + "_dir")))
                for r in data
            )
            ensure(err < mp.mpf("9e-11"), "supplement reassigned", color, suffix, err)
            print("20 archived spins vs extracted", color, basis, suffix, "max", pretty(err))
    for basis in ["S", "Y"]:
        err = [abs(r["gray_abs"] - abs(target(pts[r["chi"]], basis + "_total"))) for r in data[11:]]
        ensure(
            max(err) < mp.mpf("8.66e-7") if basis == "S" else min(err) > mp.mpf("9.54e-5"),
            "Fig 1 gray",
        )
        print("gray residual range 0.55-0.95", basis, pretty(min(err)), pretty(max(err)))
    for s in ["0", ".7", ".8", ".95"]:
        x = get(runs, s, levels(s)[-1])
        r = data[int(mp.mpf(s) * 20)]
        y, f = z(x, "Y_dir"), z(x, "S_dir")

        def mismatch(a, b):
            return max(abs(abs(v) - r[name + "_abs"]) for v, name in [(a, "blue"), (b, "green")])

        ensure(
            mismatch(f, y) < mp.mpf("1e-10")
            and max(abs(mp.arg(v) - r[name + "_arg"]) for v, name in [(f, "blue"), (y, "green")])
            < mp.mpf("1e-10"),
            "corrected labels",
        )
        if s != "0":
            ensure(mismatch(y, f) > mp.mpf("2e-4"), "mutant survived")
        print(
            "chi",
            s,
            "Fig 3 max magnitude residual printed / reversed",
            pretty(mismatch(y, f)),
            pretty(mismatch(f, y)),
        )
        if s == ".8":
            ensure(
                abs(f.real - r["black_abs"]) < mp.mpf("1.5e-10")
                and r["black_arg"] == 0
                and abs(f.imag) > mp.mpf(".00004"),
                "anomalous zero phase",
            )
            print(
                "  black minus Re(S)", pretty(r["black_abs"] - f.real), "Im(S)", pretty(f.imag, 12)
            )
        ty = z(x, "Y_total")
        ts = z(x, "S_total")
        if s != "0":
            ensure(
                abs(abs(ts) - r["gray_abs"]) < mp.mpf("9e-7")
                and abs(abs(ty) - r["gray_abs"]) > mp.mpf("0.0001"),
                "gray",
            )
        total = r["TableII"] * mp.exp(1j * r["TableIII"]) + r["II_mixed"] * mp.exp(
            1j * r["III_mixed"]
        )
        print(
            "  |S|,|Y|",
            pretty(abs(f), 24),
            pretty(abs(y), 24),
            "full printed sum modulus bias vs Y (%)",
            pretty(100 * (abs(total) / abs(ty) - 1), 12),
        )
    bias = 100 * (r["TableII"] / abs(y) - 1)
    print("0.95 arguments Y, S", pretty(mp.arg(y), 16), pretty(mp.arg(f), 16))
    print(
        "0.95 Table II",
        pretty(r["TableII"], 20),
        "Table III",
        pretty(r["TableIII"], 20),
        "direct fit vs Y %",
        pretty(bias, 18),
        "basis %",
        pretty(100 * (abs(f) / abs(y) - 1), 18),
        "fit vs S %",
        pretty(100 * (r["TableII"] / abs(f) - 1), 18),
    )
    ensure(abs(bias - mp.mpf(".98657311")) < mp.mpf("5e-9"), "bias")
    for chi, re, im in [
        ("0", ".1531", "-.0104"),
        ("0.6864", ".1399", "-.0028"),
        ("0.692085", ".1396", "-.0027"),
        ("0.7464", ".1369", "-.0024"),
        ("0.8038", ".1336", "-.0021"),
        ("0.8578", ".1297", "-.0021"),
    ]:
        v = lines(T / "records" / ("points" if chi != "0" else "extra") / (chi + ".jsonl"))[0]
        ref = mp.mpc(re, im)
        ensure(
            gap(target(v, "Y_total"), ref) < mp.mpf("5e-5")
            and (chi == "0" or gap(target(v, "S_total"), ref) > mp.mpf("5e-5")),
            "Zhang S34",
        )
    z0 = z(get(runs, "0", 3), "Y_total")
    print(
        "Zhang v2 S34 passes all six Y, excludes S at five nonzero spins. S19 residual",
        pretty(z0 - mp.mpc(".153122626963", "-.010443911002")),
    )


def regress():
    # Robustness to extending the fit window to the later four samples.
    leads = {r["k"]: r for r in lines(T / "records/leading/1.jsonl")}
    grid = {k: lines(T / f"records/charts/{k}-96-19-48.jsonl")[0] for k in range(4, 13)}
    for key in primary[1:]:

        def scale(ks):
            b = lambda k: mp.sqrt(1 - (1 - mp.power(10, -k)) ** 2)
            X = mp.matrix([[1, b(k), target(leads[k], key, 30)] for k in ks])
            Y = mp.matrix([z(grid[k], key) for k in ks])
            return mp.qr_solve(X, Y)[0][2]

        early, all9, late = [scale(ks) for ks in (range(4, 9), range(4, 13), range(8, 13))]
        print(
            "free multiplier",
            key,
            "4:8",
            pretty(early, 9),
            "4:12",
            pretty(all9, 9),
            "8:12",
            pretty(late, 9),
        )
        ensure(abs(early - mp.mpc("1.012", "-.014")) < mp.mpf(".0012"), "regression")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", action="store_true")
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument(
        "--solve",
        choices=spins,
        help="Fresh solve at one spin, independent of all archived files",
    )
    args = parser.parse_args()
    if args.solve:
        from contextlib import redirect_stdout

        with tempfile.TemporaryDirectory() as wd:
            path = Path(wd) / "raw.json"
            for s, i, ctrl in all_jobs():
                if s != args.solve:
                    continue
                with redirect_stdout(sys.stderr):
                    if not ctrl:
                        generate(s, i, path)
                    r = solve(path, controls=ctrl, progress=True)
                print(json.dumps(r, sort_keys=True, separators=(",", ":")), flush=True)
        return
    intervals()
    if args.pdf:
        pdfs()
    runs = lines(ROOT / "independent.jsonl")
    if args.rebuild:
        runs = rebuild(runs)
    else:
        print(
            "Using archived independent arithmetic. Pass --rebuild to regenerate, --pdf for live PDF extraction."
        )
    solver_checks(runs)
    literature(runs)
    regress()
    print("PASS independent comparisons. Continuum errors and radiation prescription remain open.")


if __name__ == "__main__":
    main()
