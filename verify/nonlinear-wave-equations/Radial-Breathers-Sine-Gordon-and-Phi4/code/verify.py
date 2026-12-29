#!/usr/bin/env python3
"""Check all archived records and reductions with rational arithmetic and no network."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import factorial
from pathlib import Path
import re
import subprocess
import sys

sys.dont_write_bytecode = True
from rational import (Box, bessel_intervals, euler_interval, log_unit, moment,
                      pi_interval, root, term_bound)

ROOT = Path(__file__).resolve().parent
RECORDS = ROOT/"records"
PINS = {
    "base.txt": "4b2167fb748f0503180f628c0242a165f87e83b746a68a467c43eb27182b4b12",
    "bessel.txt": "4777e0a4c712a1a19c8f491b204bd84906f7ab193fd8d69af9ab522d6ca0aa73",
    "direct.txt": "4a467d8cf09b5df570d908dc765dd650ffde3b68482fffb23383116d231bc60b",
    "inner.txt": "960690757dbb4cd47573ef4801d3394b133303a623834db58abf828916a4746a",
    "outer.txt": "4843ef11d651a842524ef09074088bffcc268acce2f15ebaba6b34814573038d",
    "reduce.txt": "434e66f39368d7f43d23591b848975ab9e12116dec13b001547cdf185706aceb",
    "symbolic.log": "605f94dc746015bbbded3fec10f07c6e0d9da32d6f752d56e240b8cade113511",
    "replays.json": "0b304bdc26a8ab4e9e45bbf23c02f8056ebdf669c863af08a8a173de8d7ec566",
}
INTERVAL = re.compile(r"(\S+) \[(-?\d+),(-?\d+)\]e-(\d+)")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory():
    rows = []
    for path in sorted(ROOT.rglob("*")):
        name = path.relative_to(ROOT).as_posix()
        require(not path.is_symlink() and "\n" not in name and "\\" not in name, "unsafe path")
        if path.is_dir() or name == "SHA256SUMS":
            continue
        require(path.is_file(), name)
        rows.append(f"{digest(path)}  {name}\n")
    return "".join(rows).encode()


def paired_jobs():
    # Each archived stdout is either a whole file or a contiguous part of base.txt.
    # These are historical logs. The serial port's file digests are in SHA256SUMS.
    archive = json.loads((RECORDS/"replays.json").read_text())
    require(archive["arch"] == "x86_64" and archive["flint"].startswith("3.0.1-"), "reference platform")
    require(archive["release"] == ["-O2"] and
            {"-fsanitize=address,undefined", "-ftrapv", "-fno-sanitize-recover=all"}
            <= set(archive["checked"]), "reference options")
    base = (RECORDS/"base.txt").read_bytes().splitlines(True)
    segments = [("real-axis", 0, 7), ("well", 7, 12), ("finite2", 12, 13),
                ("coarse-outer", 13, 16), ("strip0", 16, 24), ("strip8", 24, 32)]
    data = {tag:b"".join(base[i:j]) for tag, i, j in segments}
    data.update({n:(RECORDS/(n+".txt")).read_bytes()
                 for n in ("bessel", "inner", "outer", "direct", "reduce")})
    require(data.keys() == archive["jobs"].keys(), "complete paired records")
    sources = {}
    for tag, buffer in data.items():
        job = archive["jobs"][tag]
        for item, sha in job["input_sha256"].items():
            require(sources.setdefault(item, sha) == sha, "consistent historical input")
            if item.endswith(".txt"):
                require(sha == PINS[item], "reduction input")
        require(job["release"]["exe_sha256"] != job["checked"]["exe_sha256"], "distinct builds")
        for mode in ("release", "checked"):
            result = job[mode]
            require(result["exit"] == 0 and not result["stderr"], tag+" exit")
            require(hashlib.sha256(buffer).hexdigest() == result["stdout_sha256"], tag+" stdout")
    require({s for s in sources if s.endswith("pp")} == {p.name for p in (ROOT/"src").glob("*pp")},
            "producer coverage")


def parse(text):
    rows = {}
    status = []
    for line in text.splitlines():
        match = INTERVAL.fullmatch(line)
        if not match:
            status.append(line)
            continue
        key, a, b, d = match.groups()
        require(key not in rows, "duplicate interval")
        require(0 < int(b)-int(a) <= 2 and int(d) <= 125, "invalid endpoints")
        rows[key] = Box(F(int(a), 10**int(d)), F(int(b), 10**int(d)))
    return rows, status


def repaired_robin(q_envelope=F("1.01e-23")):
    # Dirichlet integral gain on the exterior. The one-step improvement
    # is needed before comparing the Robin residual with the response.
    q55, z = F("1e-23"), F("6e-15")
    improved = q55 + (2*q55)**3*F(111, 4)/55
    require(improved < q_envelope, "Dirichlet gain")
    term = 6*q_envelope**2*z/4
    fifth = q_envelope**5*(F(55, 6)+F(1, 36))
    require(fifth < F("1e-108"), "quintic")
    require(term + F("1e-108") < 10**20*F("1e-80"), "Robin comparison")
    require(term == F("9.1809e-61"), "Robin value")
    require(55*F("1e-16") + 6*q_envelope**2*z/4
            + q_envelope**5*(F(55, 8)+F(1, 32)) < z, "Z ball")
    require(2*(76*F("1e-33"))**3/76**2 < F("1e-86"), "refined shot")
    require(2*F("1e-20")**3/48**2 < F("1e-63"), "first shot")


def contour():
    beta = F(factorial(199)*factorial(899), factorial(1099))
    scale = 10**52*F(50, 41)**200
    err = 3*10**95*F(2, 3)**1100 + 8*scale*beta + 800*scale*F(2, 3)**899
    require(beta < F("1e-215") and err < F("7e-87") < F("1e-80"), "contour")
    require(8*(F(1, 25)+F(2, 125)) < F(1, 2), "weighted integral")


def calculate_constants():
    pi = pi_interval()
    k, kw = root(8), root(3)
    log2 = log_unit(2)
    gamma = euler_interval(log2)
    special = bessel_intervals(pi, k)
    prefix = sum(F((-2)**j, factorial(j)**2)*(10-F(8, j+1)+F(6, 2*j+1)) for j in range(5))
    require(prefix == F(-1118, 945) < -1, "alternating upper bound")
    tail = term_bound(40)
    require(tail < F("1.77e-85") and 2*term_bound(41) < tail, "angular tail")
    mu = Box(sum(moment(j) for j in range(40))).inflate(tail)
    require(mu.includes(special["K_Struve"]) and mu.includes(special["K_Bessel"]),
            "independent special functions")
    special.update(K_mu=mu, tail=tail)
    k1 = 6/kw
    t = 2/kw + F(7, 3)
    k2 = 7 + F(3, 2)*t*t
    require((16*(1 + k1*k1 + 2*k2 + 4*k1)).hi < 1241, "quadratic constant")
    return pi, k, kw, log2, gamma, special


def validate(texts, constants):
    pi, k, kw, log2, gamma, special = constants
    tables = {}
    for key, text in texts.items():
        tables[key], status = parse(text)
        expected = []
        if key == "base":
            expected = ["real R=48 U=rQ in (0,1e-20) at R; left U'+U>1e-63; right U'+U<0",
                        "uniform real S polynomial radius <1e-51; positive",
                        "well m=2 N=748 H_tail<1e-39 L_tail<1e-36"]
            expected += [f"strip {i} step=16 through=128 q<60 derivative<8000" for i in range(16)]
        if key == "bessel":
            expected = ["flat analytic identity (entire transform)"]
        require(status == expected, key+" status")
    w, u, b, i, o, d = [tables[k] for k in ("base", "direct", "bessel", "inner", "outer", "reduce")]
    require([len(t) for t in (w, u, b, i, o, d)] == [13, 1, 9, 4, 5, 22], "record counts")
    for key, z in special.items():
        require(b[key].includes(z), key)
        require(b[key].hi-b[key].lo <= F("1e-76"), key+" precision")
    for key, old in [("P", "y*"), ("Q0", "Q(0)"), ("CZ", "Zfinite"), ("Jq", "action"), ("Z0", "Z0")]:
        require(w[old].includes(o[key]), key+" refinement")
        require(o[key].hi-o[key].lo <= F("1e-69"), key+" precision")
    P, Z, J = o["P"], o["CZ"], o["Jq"]
    require(w["S(0)"].includes(2*o["Q0"]/kw), "S(0)")
    require(w["sqrt8*y*"].includes(k*P) and w["sqrt3*y*"].includes(kw*P), "thresholds")
    K = w["K=2Res"]
    require(u["well.direct"].includes(K), "direct comparison")
    require(K.lo == F(5340380358988354637309720806511, 10**33) and
            K.hi == F(5340380358988354637309720806513, 10**33), "well bracket")
    half = pi*K/2
    for key, z in [("numerator", kw*K), ("residue", K/2), ("half_jump_abs", half)]:
        require(w[key].includes(z), key)
    for z in [K, half]:
        require(z.lo*10**32//1 == z.hi*10**32//1 and F("0.001") <= z.lo < z.hi < F("0.01"),
                "30 common significant digits")
    require(F("0.00838866")-half.lo < F("1.02e-8") and half.hi < F("0.00838866"),
            "historical well comparison")
    require(i["frequency"].includes(0), "detuning")
    require(i["log_per_res"].includes(F(136, 15)), "log coefficient")
    for name in ("G_partial", "G_tail_per_res"):
        require(i[name].hi - i[name].lo <= F("1e-92"), name+" precision")
    mu = b["K_mu"]
    fp = (i["G_partial"] + mu/2*i["G_tail_per_res"]).inflate(F("1e-80"))
    core = (fp - mu/2*i["log_per_res"]*(F(3, 2)*log2 + gamma))/(P*k*mu)
    shift = -3*k*Z/2
    prop = (9*P - 4*J)/(2*k)
    pl = -k*2/5 - 4/(3*k)
    sg = dict(K_mu=mu, K_eps=mu/P, M_abs=-mu/2, kP=k*P, leading=-pi*mu,
              p_log=pl, c1=pl/P, fp=fp, core=core, shift=shift, propagation=prop,
              c2=core+shift+prop)
    pl = -kw*26/9 - 4/(5*kw)
    log10 = 3*log2 + log_unit(F(5, 4))
    extra = 12*(F("1e-50") + 140*log10*F("2.5e-33"))
    require(extra.hi < F("1e-29"), "finite part allowance")
    finite = w["finite2"].inflate(extra.hi)
    core = (finite/(kw*K) + pl*(log_unit(kw)-log2+gamma))/P
    shift = -65*kw*(P*Z-F(1, 6))/(6*P)
    prop = (4*P-12*J/5)/(2*kw)
    well = dict(K=K, half=half, kP=kw*P, leading=pi*P*K, p_log=pl, c1=pl/P,
                core=core, shift=shift, propagation=prop, c2=core+shift+prop)
    for tag, vals in (("sg", sg), ("well", well)):
        for name, val in vals.items():
            key = tag+"."+name
            require(d[key].includes(val), key)
            digits = {"well.core":25, "well.c2":25, "well.K":31, "well.half":31, "well.leading":30}.get(key, 64)
            require(d[key].hi - d[key].lo <= F(2, 10**digits), key+" precision")


def negative_tests(texts, constants):
    # Bypass the hashes here. Each corrupted input has to violate the named
    # numerical or structural condition even if its digest is recomputed.
    cases = [
        ("base", "strip 15", "strip 14", "base status"),
        ("base", "H_tail<1e-39", "H_tail<1e-29", "base status"),
        ("base", "5340380358988354637309720806511", "5340380358988354637309720806512", "well bracket"),
        ("direct", "53403803589883546373097208065", "53403803589883546373097208066", "direct comparison"),
        ("base", "267019017949", "267119017949", "residue"),
        ("outer", "64608712098", "64608712099", "CZ refinement"),
        ("bessel", "-19654809527", "-19654809528", "J0"),
        ("bessel", "974919804244", "974919804245", "H1"),
        ("bessel", "-1202435622111", "-1202435622112", "K_Bessel"),
        ("inner", "[-1,1]e-86", "[1,2]e-86", "detuning"),
        ("inner", "906666666666", "906666666667", "log coefficient"),
        ("reduce", "-312498196490", "-312498196491", "sg.c2"),
    ]
    for file, old, new, expected in cases:
        require(old in texts[file], "missing test site")
        try:
            validate({**texts, file:texts[file].replace(old, new)}, constants)
        except ValueError as exc:
            require(str(exc) == expected, f"expected {expected}, got {exc}")
        else:
            raise RuntimeError("missed mutation " + expected)
    try:
        repaired_robin(F("2e-23"))
    except ValueError as exc:
        require(str(exc) == "Robin comparison", "Robin mutation")
    else:
        raise RuntimeError("missed loose exterior bound")
    print("PASS 13 negative controls including the loose Robin estimate")


def check_sources():
    def source(name):
        return (ROOT/"src"/name).read_text()
    require('P1[j]=scale(L[j-2],s/j);' in source("variation.hpp"), "well moment")
    require('if(l)arb_addmul(s.v,u[0].v,v[0].v,precision);' in source("inner.cpp"), "zero mode")
    require('if(sign==1 && x>5' in source("path.hpp") and 'abs(t)>A("1e20")' in source("path.hpp"),
            "refined exterior")
    require('Precision prec(768);\n    init=A(qstr);' in source("outer.cpp"), "shot precision")
    require('ordered_map' in source("arb_core.hpp") and 'std::thread' not in source("arb_core.hpp"),
            "serial evaluation")
    require(sorted(i + 16*j for i in range(16) for j in range(9 if i == 0 else 8)) == list(range(129)),
            "strip coverage")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic", action="store_true", help="Also run the two optional SymPy checks")
    args = parser.parse_args()
    require((ROOT/"SHA256SUMS").read_bytes() == inventory(), "manifest")
    for name, pin in PINS.items():
        require(digest(RECORDS/name) == pin, "record digest " + name)
    paired_jobs()
    print("PASS complete file inventory, 8 record digests and 11 paired output records")
    check_sources()
    repaired_robin()
    contour()
    print("PASS source checks, 129 strip columns, Robin and contour budgets")
    texts = {Path(n).stem:(RECORDS/n).read_text() for n in PINS if n.endswith(".txt")}
    constants = calculate_constants()
    validate(texts, constants)
    print("PASS rational Bessel, Struve and moment enclosures and the alternating upper bound")
    print("PASS shooting refinements, nested well integrals and 30 common significant digits")
    print("PASS all 22 reduction intervals with outward rational bounds including both error allowances")
    negative_tests(texts, constants)
    if args.symbolic:
        logged = subprocess.check_output([sys.executable, "-B", str(ROOT/"sg_phi4_raw.py")])
        require(logged == (RECORDS/"symbolic.log").read_bytes(), "symbolic record")
        print("PASS symbolic record")
        from check_jet import identities
        identities()


if __name__ == "__main__":
    main()
