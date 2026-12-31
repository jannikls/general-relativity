#!/usr/bin/env python3
"""Offline verification with elementary rational series. No FLINT or network needed."""
from fractions import Fraction as R
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import json
import re

HERE = Path(__file__).resolve().parent
LIB = HERE


def check(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    def pairs(items):
        result = dict(items)
        check(len(items) == len(result), "duplicate key")
        return result

    def reject(_):
        raise ValueError("noninteger literal")

    return json.loads(path.read_bytes(), object_pairs_hook=pairs, parse_float=reject,
                      parse_constant=reject)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipts():
    from datetime import datetime
    baseline = HERE / "x86a-release.json"
    modes = {"release": ["-O2", "-DNDEBUG"],
             "checked": ["-O1", "-fno-omit-frame-pointer", "-fsanitize=address,undefined",
                         "-fno-sanitize-recover=all", "-ftrapv", "-no-pie"]}
    for host, node in (("x86a", "node-1"), ("x86b", "node-2")):
        info = read(HERE / f"{host}-receipt.json")
        check(info["system"] == "Linux" and info["arch"] == "x86_64" and
              info["host"] == node and "13.3.0" in info["compiler"], "toolchain")
        check(datetime.fromisoformat(info["started"]) < datetime.fromisoformat(info["finished"]),
              "worker timestamps")
        check(info["worker_environment"] == dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
              GRPROOF_LOCAL_MAX_THREADS="1", ASAN_OPTIONS="detect_leaks=1:halt_on_error=1",
              UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"), "worker environment")
        check(re.fullmatch("[0-9a-f]{64}", info["runner_sha256"]), "historical runner digest")
        check(set(info["source"]) == {"engine.cpp", "include/grproof/arb_core.hpp",
              "include/grproof/v5/validated_kernel.hpp", "include/grproof/v5/assumption_ledger.hpp"},
              "input names")
        for name, h in info["source"].items():
            if name != "engine.cpp" and not LIB.exists():
                print("External header unavailable", name)
            else:
                check(h == digest((HERE if name == "engine.cpp" else LIB) / name), "source " + name)
        check(set(info["runs"]) == set(modes), "modes")
        for name, flags in modes.items():
            stream = HERE / f"{host}-{name}.json"
            cmd = ["g++", "-std=c++20", "-pthread", "-Wall", "-Wextra", "-Iinclude", "-ffp-contract=off",
                   "-Werror", *flags, "engine.cpp", "-lflint", "-lmpfr", "-lgmpxx", "-lgmp", "-o", "engine"]
            run = info["runs"][name]
            check(run["command"] == cmd and run["sha256"] == digest(stream) and
                  run["status"] == 0 and run["stderr"] == "" and
                  re.fullmatch("[0-9a-f]{64}", run["binary_sha256"]), "build " + name)
            check(stream.read_bytes() == baseline.read_bytes(), "unequal traces")
        check(info["runs"]["release"]["binary_sha256"] != info["runs"]["checked"]["binary_sha256"],
              "identical binaries")
        print("PASS", host, "paired execution record", digest(baseline))
    return read(baseline)


# Rational intervals. Keep exact arithmetic apart from explicitly directed rounding.
M = 2**800


def floor_grid(x):
    return R(x*M//1, M)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = R(lo)
        self.hi = R(lo if hi is None else hi)
        check(self.lo <= self.hi, "inverted interval")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        y = box(other)
        return Interval(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = box(other)
        z = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Interval(min(z), max(z))

    __rmul__ = __mul__

    def inv(self):
        check(self.lo*self.hi > 0, "division by interval containing zero")
        return Interval(1/self.hi, 1/self.lo)

    def __truediv__(self, y):
        return self * box(y).inv()

    def __rtruediv__(self, y):
        return y * self.inv()

    def outward(self):
        return Interval(floor_grid(self.lo), -floor_grid(-self.hi))


def box(x):
    return x if isinstance(x, Interval) else Interval(x)


def root(x):
    y = box(x)
    check(y.lo >= 0, "negative radicand")
    a, b = [isqrt(v*M*M//1) for v in (y.lo, y.hi)]
    return Interval(R(a, M), R(b + (b*b < y.hi*M*M), M))


def exp_pos(x):
    check(type(x) is R and 0 <= x <= 1, "Taylor range")
    term = total = R(1)
    for n in range(1, 180):
        term *= x/n
        total += term
    return Interval(total, total + 2*term*x/180).outward()


def inverse_series(n, alternating=True):
    # atan(1/n) or atanh(1/n).
    check(n >= 2, "inverse series radius")
    total = R(0)
    for i in range(410):
        total += R((-1)**i if alternating else 1, (2*i+1)*n**(2*i+1))
    rem = R(2, 821*n**821)
    return Interval(total-rem, total+rem).outward()


def reach(a, scale=R(1)):
    # Alternating binomial sequence. Bound the remainder term by its size at a=0.
    c = 4-scale*scale
    coeff, total, count = R(1), R(0), 470 if scale == 1 else 40
    for i in range(count):
        j = 6*i+2
        total += floor_grid(coeff*(1-a**j)/j)
        coeff = -coeff*(2*i+1)*scale*scale/(2*c*(i+1))
    tail = abs(coeff)/(6*count+2)
    return (Interval(total-tail, total+R(count, M)+tail)/root(c)).outward()


def sampler(degree):
    # Polynomial coefficients of p before normalization.
    p = [comb(degree, i//2)*(-1)**(i//2) if i % 2 == 0 else 0 for i in range(2*degree+1)]

    def diff(a):
        return [i*u for i, u in enumerate(a) if i]

    def inner(a, b):
        return sum(R(2*u*v, i+j+1) for i, u in enumerate(a)
                   for j, v in enumerate(b) if not (i+j) % 2)

    n = inner(p, p)
    values = {3: (R(39, 10), R(429, 10), R(429, 350), R(1, 15), R(48233, 36036)),
              5: (R(35, 6), 95, R(4199, 4158), R(1, 23), R(11913079, 7759752))}
    first, second, l1, variance, finite = values[degree]
    check(inner(diff(p), diff(p))/n == first, "p prime")
    check(inner(diff(diff(p)), diff(diff(p)))/n == second, "p double prime")
    check(inner([1], p)**2/n == l1, "p L1")
    check(inner(p, [0]+p) == 0 and inner(p, [0, 0]+p)/n == variance, "moments")
    # For 0<=x<=2 expand ∫_{-1}^{1-x} p(u) p(u+x) du.
    corr = [R(0)]*(4*degree+2)
    for i, a in enumerate(p):
        for j, b in enumerate(p):
            for k in range(j+1):
                r = i+j-k+1
                factor = R(a*b*comb(j, k), r)/n
                for t in range(r+1):
                    corr[t+k] += factor*comb(r, t)*(-1)**t
                corr[k] -= factor*(-1)**r
    check(corr[0] == 1, "unit autocorrelation")
    cost = -sum(c*2**i/i for i, c in enumerate(corr) if i)
    check(cost == finite, "finite part")
    return n, first, second, l1, variance, cost


def reference():
    pi = 16*inverse_series(5)-4*inverse_series(239)
    log2 = 2*inverse_series(3, False)
    n, d1, d2, l1, variance, cost = sampler(5)
    beta, flat = cost-log2, R(d2, 12)/(pi*pi)
    unit = R(d2, 24)+d1/2+beta+1+l1/pi
    balls = dict(norm_square=n, variance=variance, leading_weight=R(d2, 24),
                 second_weight=d1/2, log_weight=beta, commutator_weight=l1/pi,
                 unit_envelope=unit, flat_weight=flat)
    tests = dict(log_sign=(log2, sum(R(1, 2*j) for j in range(1, 11))),
                 log_positive=(0, beta), log_gain=(beta, d1/4+log2), flat_positive=(0, flat))
    rejected = dict(log_wrong_sign="finite part sign")

    linear = R(27, 256)/pi
    b = R(8, 3)
    balls.update(duration=b, linear_mass=R(8, 9), linear_derivative_energy=R(3, 8),
                 linear_budget=R(3, 4), linear_integral_floor=R(3, 32)/pi,
                 linear_sup_floor=linear)
    tests.update(launch=(R(3, 2), root(3)), linear_surplus=(0, R(3, 4)))

    # c is the smaller root of 5c^2-26c+15. Independently integrate in t=s/b.
    c = 15/(13+root(94))
    f = [1, -1-c, c]
    fp = [-1-c, 2*c]
    def norm(a):
        return sum(R(1, i+j+1)*v*w for i, v in enumerate(a) for j, w in enumerate(a))
    m, e = b*norm(f), norm(fp)/b
    improved = (R(3, 2)-2*e)/(8*pi*m)
    balls.update(polynomial_c=c, polynomial_mass=m, polynomial_derivative_energy=e,
                 polynomial_sup_floor=improved)
    tests.update(polynomial_positive=(0, c), polynomial_monotone=(c, 1),
                 polynomial_gain=(linear, improved))

    def residual(x):
        part = exp_pos(4*x/3)
        return (3-4*x)*part*part*part*part-(3+4*x)
    lo, hi = R("0.71812801805795155550"), R("0.71812801805795155551")
    low, high = lo**2/(4*pi), hi**2/(4*pi)
    balls.update(robin_lower=lo, robin_upper=hi, optimal_floor_lower=low, optimal_floor_upper=high)
    tests.update(robin_order=(lo, hi), robin_left=(0, residual(lo)), robin_right=(residual(hi), 0),
                 optimal_gain=(improved, low), optimal_lower=(R("0.04103872678484903347"), low),
                 optimal_upper=(high, R("0.04103872678484903348")))
    rejected.update(drop_weight="missing factor", excessive_gain="root too small")

    lam, eps = R(1, 1024), R(1, 2**40)
    eighth, fourth = linear/2**80, linear/2**40
    second, width = linear/(2**20*(1+10*log2)), root(root(R(95*256, 27*12)/pi))
    balls.update(epsilon=eps, **{"lambda": lam}, species_length=R(1, 2**20),
                 scale_eighth_comparator=eighth, scale_fourth=fourth, scale_second_log=second,
                 flat_width_multiplier=width)
    tests.update(scale_species_smaller=(R(1, 2**20), lam), eighth_weaker=(eighth, fourth),
                 fourth_weaker=(fourth, second), fourth_allows=(fourth, eps),
                 second_forbids=(eps, second), flat_lower=(2, width), flat_upper=(width, 3))
    rejected.update(fourth_excludes="insufficient comparison")
    clean = linear/2**20
    annuli = 2**21-2**14
    logloss = 1024*(1+10*log2)
    balls.update(scale_second_clean=clean, T=R(1, 32), sum_far=annuli, diagonal=2**20,
                 leading=2**20, log_loss=logloss, d6=R(1, 16), sample_diameter=R(1, 16))
    k2 = linear*linear
    balls.update(quarter_clean_limit=k2, quarter_log_limit=k2*k2)
    tests.update(quarter_clean_exclusion=(eps, k2), quarter_log_exclusion=(eps, k2*k2),
                 log_weakening=(linear/2**30, second),
                 unit_piece_total=(2**20+annuli+logloss, 2**22))
    tests.update(log_free_gain=(second, clean), penultimate_below_endpoint=(R(1, 32), R(1, 16)),
                 dyadic_cost=(annuli, 2**21), log_cost=(logloss, 2**20))
    rejected.update(only_first_annulus="positive tail")

    ell, B0 = R(1, 2048), R(1, 5)
    J = reach(R(0), ell)
    bound = J+R(1, 20)
    slope = 2*exp_pos(R(2, 3))*exp_pos(R(2, 3))
    gradient = R(5, 64)*slope
    compactness = R(13, 3)*bound*bound
    ADM = R(1, 4096)
    mass = ell*bound*compactness
    balls.update(J=J, subthreshold_span=J-B0, subthreshold_outer_y=bound,
                 subthreshold_slope=slope, subthreshold_gradient=gradient,
                 subthreshold_compactness=compactness, subthreshold_mass=mass,
                 subthreshold_ADM_margin=ADM-mass)
    tests.update(J_lower=(R("0.25000000558793566"), J), J_upper=(J, R("0.25000000558793567")),
                 J_nondegenerate=(B0, J), L_increasing=(3*ell**2, 4), collar_step=(slope, 8),
                 collar_gradient=(gradient, R(5, 8)), collar_density=(12+gradient*gradient, 13),
                 collar_compactness=(compactness, 1), pulse_compactness=(ADM, compactness),
                 mass_available=(mass, ADM), contact_lower=(B0, reach(R(4472, 10000), ell)),
                 contact_upper=(reach(R(4473, 10000), ell), B0),
                 contact_nonempty=(0, R(4472, 10000)), contact_before_singularity=(0, J-B0))
    rejected.update(immediate_trap="insufficient compactness", early_protected="below threshold")
    v = root(1-compactness)
    balls.update(min_inward_speed_bound=v, weighted_ricci_floor=2*v,
                 weighted_stress_floor=v/(4*pi), core_ricci_floor=2,
                 core_stress_floor=1/(4*pi), rim_ricci_floor=R(14, 5), rim_stress_floor=R(7, 20)/pi)
    tests.update(whole_initial_slice=(R(39, 50), v), core_cost_stronger=(v, 1),
                 rim_cost_stronger=(1, R(7, 5)))
    rejected.update(zero_final_turn="strict reversal")

    a = root(3)
    balls.update(background_vi=-2*a, background_vf=a, background_floor=4*a,
                 background_reversal=6*a, background_early_stress_lower=a/2)
    tests.update(background_turn=(4*a, 6*a), background_mismatch=(0, a/2))
    rejected.update(background_coupled="early NEC mismatch")
    d = a*(1-4*exp_pos(R(1, 4))/27)/(8*pi)
    X2 = 256+root(64264)
    deficit = (X2-384)/(256*pi*root(2))
    w = (root((X2-96)/96)-a)/4
    balls.update(d_min=d, bounce_Ng=R(45, 64)*pi, bounce_Xb=384, bounce_X2=X2,
                 bounce_deficit_lower=deficit, bounce_w_lower=w, bounce_floor_lower=2*w,
                 bounce_reversal_lower=4*w)
    tests.update(bounce_reversal_positive=(0, w), bounce_deficit_comparison=(d, deficit),
                 bounce_species=(180*pi, 270*pi), bounce_upper_root=(X2, 512))
    rejected.update(bounce_low="high species curvature")
    return balls, tests, rejected


def bounds(raw):
    check(type(raw) is list and len(raw) == 3 and all(type(v) is int for v in raw), "dyadic type")
    a, b, e = raw
    check(a <= b and abs(e) <= 4096, "dyadic range")
    return Interval(a*R(2)**e, b*R(2)**e)


def contains(outer, inner, label):
    y = box(inner)
    check(outer.lo <= y.lo <= y.hi <= outer.hi, "containment " + label)


def trace(data, flint):
    balls, tests, rejected = reference()
    check(type(data) is list and len(data) == 2, "precision inventory")
    previous = {}
    for bits, row in zip((256, 512), data):
        check(set(row) == {"bits", "flint", "balls", "inside_bits", "inequalities", "predicates", "rejected"},
              "ledger schema")
        check(row["bits"] == bits and row["inside_bits"] == (256 if bits == 512 else None)
              and row["flint"] == flint, "precision or library")
        check(set(row["balls"]) == set(balls) and set(row["inequalities"]) == set(tests)
              and row["predicates"] == {} and row["rejected"] == rejected, "ledger inventory")
        current = {}
        for label, (a, b) in row["inequalities"].items():
            lo, hi = bounds(a), bounds(b)
            check(lo.hi < hi.lo, "strict comparison " + label)
            left, right = tests[label]
            contains(lo, left, label)
            contains(hi, right, label)
            current[label+"_left"], current[label+"_right"] = lo, hi
        for label, raw in row["balls"].items():
            current[label] = bounds(raw)
            contains(current[label], balls[label], label)
        for label, v in current.items():
            check(v.lo == v.hi or (v.hi-v.lo)*2**(170 if bits == 256 else 420) < min(abs(v.lo), abs(v.hi)),
                  "width " + label)
            if previous:
                contains(previous[label], v, "nesting " + label)
        previous = current
        print("PASS", bits, "bits,", len(balls), "balls,", len(tests), "strict comparisons,",
              len(rejected), "rejections, rational replay incl. all operands")


if __name__ == "__main__":
    trace(receipts(), "3.0.1")
