"""Offline checks of the coupled horizon histories. Uses only the standard library."""
import csv
from hashlib import sha256
from itertools import product
from math import cos, sin, log, sqrt, fsum, gcd, isfinite, isclose
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import reduce as reduction
from stencil import coefficients

DATA = reduction.DATA
REFS = ("irg", "gnc")
TARGET = 1e-4
DELTA = 2.050928966177988
GRIDS = ("192-8-16", "240-10-24", "300-12-36")
WIDE = {"wide-" + x for x in (*GRIDS, "300-12-12", "300-12-16", "300-12-18", "300-12-24")}
NARROW = {x.replace("wide-", "narrow-") for x in WIDE} | {"narrow-300-12-8", "narrow-352-14-36"}


def require(test, message):
    if not test:
        raise ValueError(message)


def table(file):
    with (DATA / file).open() as stream:
        return list(csv.DictReader(stream))


def compare(file, result):
    expected = list(csv.reader(result.splitlines()))
    actual = list(csv.reader((DATA / file).read_text().splitlines()))
    require(len(expected) == len(actual), file)
    for i, (row, saved) in enumerate(zip(expected, actual)):
        require(len(row) == len(saved), file)
        for a, b in zip(row, saved):
            # Allow for differences in summation between Python releases.
            if a != b:
                require(isclose(float(a), float(b), rel_tol=2e-12), (file, i, a, b))


def historical():
    values = []
    for run in ("original", "replay"):
        rows = table("earlier-" + run + ".csv")
        require(len(rows) == 121 and float(rows[-1]["v"]) == 10, run)
        def field(i, tag):
            return complex(float(rows[i][tag + "re"]), float(rows[i][tag + "im"]))
        values.append(field(-1, "H") + field(-1, "C") - field(0, "C"))
        gap = abs(field(-1, "C") - field(-1, "direct"))
        require(isclose(gap, 5.59923639835e-7 if run == "original" else 9.70491365492e-8), run)
    relative = abs(values[0] - values[1]) / abs(values[0])
    require(relative > TARGET and isclose(relative, 0.000238811620998), "historical spread")
    print(f"Earlier bulk comparison exceeded 0.01% (observed {relative:.10%}).")


def histories():
    weights = coefficients()
    for weights, factor in ((weights, 1), ([2100, -600, 150, -25, 2], 2520)):
        for power in range(13 if len(weights) == 18 else 11):
            moment = sum(w*(i**power - (-i)**power) for i, w in enumerate(weights, 1))
            require(moment == factor * int(power == 1), "time differentiation moments")
    paths = reduction.datafiles()
    require({x.stem.removesuffix("-200") for x in paths} == WIDE | NARROW, "grid coverage")
    paired = ("wide-240-10-24", "wide-300-12-36", "narrow-300-12-36")
    for key in paired:
        filename = key + "-200.csv"
        require((DATA / filename).read_bytes() == (DATA / "repeat" / filename).read_bytes(), key)
    jets = (DATA / "jets-192-8-16-10.txt").read_bytes()
    require(len(jets.splitlines()) == 195, "jet count")
    entries = (DATA / "check-192-8-16-10.txt").read_text().splitlines()
    require(entries == [sha256(jets).hexdigest() + "  " + mode + ".jets"
                        for mode in ("release", "sanitize")], "short-run digests")
    data = {}
    for path in paths:
        samples = reduction.read(path)
        key = path.stem.removesuffix("-200")
        rate = int(key.split("-")[-1])
        require(len(samples) == 100 * rate + 1 and samples[0]["H"] == 0, key)
        for i, row in enumerate(samples):
            require(abs(row["v"] - 2*i/rate) < 1e-12, (key, i))
            require(all(isfinite(abs(x)) for x in row.values()), (key, i))
            require(all(row[k] >= 0 for k in ("bi", "err", "curv", "F1", "psi0", "shear")), key)
        data[key] = samples
    print("16 primary and auxiliary histories, three repeated histories and short jet digests agree.")
    return data


def convergence(data):
    compare("diagnostics.csv", reduction.diagnostics())
    compare("richardson.csv", reduction.richardson())
    report = {(r["trace"], int(r["v"])): r for r in table("diagnostics.csv")}
    fine = data["wide-300-12-36"]
    narrow = data["narrow-300-12-36"]
    for cut in (10, 200):
        keys = ["wide-" + grid for grid in GRIDS]
        for field in ("gap", "maxgap", "curvature", "bianchi"):
            a, b, c = [float(report[key + "-200", cut][field]) for key in keys]
            require(a > b > c > 0, ("joint sequence", field, cut))
        end = cut * 18
        for ref in REFS:
            x, y, z = [data[key][cut * int(key.split("-")[-1]) // 2][ref] for key in keys]
            coarse, middle = abs(x - z)/abs(z), abs(y - z)/abs(z)
            require(middle < coarse < TARGET, (ref, cut))
            print(f"{ref} at {cut} M = {z:.13g}   coarse/fine {coarse:.6g}   middle/fine {middle:.6g}")
        # Saved rows contain even steps only. This reintegration has twice the time spacing.
        h = sum(fine[j]["S"] * (1 if j in (0, end) else 4 if j % 2 else 2)
                for j in range(end + 1)) / 54
        change = abs(h - fine[end]["H"])
        spread = abs(fine[end]["gnc"] - narrow[end]["gnc"])
        require(isclose(change, 2.219e-10 if cut == 10 else 1.791e-11, rel_tol=0.002),
                "decimated Simpson integral")
        require(isclose(spread, 2.582e-12 if cut == 10 else 6.841e-7, rel_tol=0.001),
                "fine stencil spread")
        print(f"  |C-D| {fine[end]['gap']:.6g}   decimation {change:.6g}   affine stencil spread {spread:.6g}")
    # Compare only coincident saved cuts. The early near-zero signal is ill-conditioned.
    for grid in GRIDS[:2]:
        history = data["wide-" + grid]
        samples = int(grid.split("-")[-1]) // 2
        common = gcd(samples, 18)
        for ref in REFS:
            comparisons = []
            for j in range(10*common, 200*common + 1):
                a, b = history[j*samples//common], fine[j*18//common]
                require(a["v"] == b["v"], "common time")
                comparisons.append(abs(a[ref]-b[ref])/abs(b[ref]))
            require(max(comparisons) == comparisons[0] < TARGET, (grid, ref, "sampled maximum"))
    for ref in REFS:
        values = [abs(row[ref]) for row in fine[20*18:]]
        require(all(a < b for a, b in zip(values, values[1:])), "sampled growth")
    for r in table("richardson.csv"):
        require(float(r["order"]) > 3 and float(r["relative_step"]) < TARGET, r)
    return fine[::18]


def norm(values):
    return sqrt(fsum(abs(value)**2 for value in values))


def free_residual(signal, start, p, omega):
    # Refit the three complex amplitudes at the recorded exponent and frequency.
    x = [log(v/100) for v in range(start, 201)]
    orthogonal = []
    for factor in (lambda a: 1, cos, sin):
        column = [(v/100)**p * factor(omega*t) for v, t in zip(range(start, 201), x)]
        for q in orthogonal:
            weight = fsum(a*b for a, b in zip(q, column))
            column = [a-weight*b for a, b in zip(column, q)]
        scale = norm(column)
        orthogonal.append([a/scale for a in column])
    residue = signal[:]
    for q in orthogonal:
        coefficient = sum(a*b for a, b in zip(q, signal))
        residue = [a-coefficient*b for a, b in zip(residue, q)]
    return norm(residue) / norm(signal)


def fits(series):
    with (DATA.parents[1] / "angular" / "data" / "modes.csv").open() as stream:
        mode = [r for r in csv.DictReader(stream) if r["m"] == r["ell"] == "2"]
    require(len(mode) == 1 and float(mode[0]["d"]) > 0 and
            float(mode[0]["sqrt_abs_d"]) == DELTA, "angular frequency")
    windows = [(i, 200) for i in range(20, 121, 20)] + [(40, 150)]
    models = ("power", "cosine", "quadrature", "mean_delta", "mean_double")
    pending = set(product(REFS, windows, models))
    for row in table("fits.csv"):
        ref, model = row["reference"], row["model"]
        start, stop = int(row["from"]), int(row["to"])
        pending.remove((ref, (start, stop), model))
        p, phase = float(row["p"]), float(row["phase"])
        require(-2 <= p <= 6, "exponent search interval")
        a, b, c = [complex(float(row[k+"_re"]), float(row[k+"_im"])) for k in "abc"]
        def estimate(v):
            x = v/100
            t = DELTA * log(x) * (2 if model == "mean_double" else 1)
            if model == "power":
                return a * x**p
            if model == "cosine":
                return a * x**p * cos(t+phase)
            if model == "quadrature":
                return x**p * (a*cos(t) + b*sin(t))
            return x**p * (a + b*cos(t) + c*sin(t))
        def error(lo, hi):
            cuts = range(lo, hi+1)
            return norm(estimate(i)-series[i][ref] for i in cuts) / norm(series[i][ref] for i in cuts)
        require(abs(error(start, stop) - float(row["relative_L2"])) < 1e-7, "fit residual")
        if stop < 200:
            require(abs(error(stop+1, 200) - float(row["holdout_L2"])) < 2e-7, "holdout")
        else:
            require(not row["holdout_L2"], "holdout window")
        xx = [log(i/100) for i in range(start, stop+1)]
        yy = [log(abs(series[i][ref])) for i in range(start, stop+1)]
        xmean = fsum(xx) / len(xx)
        slope = fsum((x-xmean)*y for x, y in zip(xx, yy)) / fsum((x-xmean)**2 for x in xx)
        require(abs(slope - float(row["log_slope"])) < 1e-7, "log slope")
    require(not pending, "fit coverage")
    pending = set(product(REFS, range(40, 121, 20)))
    for row in table("frequency.csv"):
        ref, start = row["reference"], int(row["from"])
        pending.remove((ref, start))
        p, omega = float(row["exponent"]), float(row["frequency"])
        require(int(row["to"]) == 200 and -2 <= p <= 6 and 0.5 <= omega <= 8, "free fit window")
        signal = [s[ref] for s in series[start:]]
        res = free_residual(signal, start, p, omega)
        require(abs(res-float(row["relative_L2"])) < 1e-9, "free fit residual")
    require(not pending, "frequency scan")
    print("70 fitted curves, slopes, ten holdout errors and ten free-frequency residuals checked.")


if __name__ == "__main__":
    historical()
    fits(convergence(histories()))
