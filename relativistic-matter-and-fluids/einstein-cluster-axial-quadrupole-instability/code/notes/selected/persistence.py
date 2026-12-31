"""Exact rational substitutions for persistence.md section 3."""
from fractions import Fraction as F


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def bounds(lower, upper, density, gate, h=F(".004")):
    b = 4 * lower - 1
    delta = b**2 - (4 + 2 * b + h) * h
    check(delta > 0, "higher harmonic separation")
    M = (b + h) / delta
    N = 1 / delta
    P = (4 * h + (b + h)**2 + 4 * (b + h)) / delta**2
    R = (4 + 2 * (b + h)) / delta**2
    e = max(abs(lower - 1), abs(upper - 1)) + h
    q = F(".18") * density**2
    loss = ((4 + 2 * e) * (2 * density * M + q * (M**2 + 4 * h * N**2))
            + (e**2 + 4 * h)
            * (2 * density * P + q * (2 * M * P + 4 * N**2 + 8 * h * N * R))
            + 2 * q * (M + e * P + 4 * N + 4 * h * R))
    check(loss < gate, "derivative loss")
    check(4 - 2 * e - gate > F("1.7"), "positive derivative margin")
    print(f"t in [{lower},{upper}]  loss={loss} < {gate}  Re D' > 17/10")


def main():
    hi = F(".13")
    lo = F(".109")
    outer_hi = F(".112")
    c = F(1331, 1536)
    u5 = c * 16 / 125
    check(4 * c / 27 < hi, "u maximum and tail density")
    check(lo < u5 < outer_hi and u5 / 2 < F(".06"), "outer values")
    check(hi / (1 - 2 * hi) < F(".18"), "angular speed factor")
    check((1 - 2 * u5)**5 * F(3, 5)**2 > F(".78")**10, "lapse floor")
    check(F(".78")**2 * lo / (1 - 2 * lo) / 25 > F(".057")**2, "frequency floor")
    check(F(".00345")**2 + F(".000014")**2 < F(".0035")**2, "parameter rectangle")
    check((F(".0035") / F(".057"))**2 < F(".004"), "p radius")
    check(1 - 6 * hi + F(1, 2) > F(".70"), "interior frequency ratio")
    check(1 + hi * F(".18") / 2 < F("1.02"), "indefinite regime")
    start = 1 - 6 * outer_hi
    rows = ((".328", ".35", ".0025", ".65"),
            (".35", ".40", ".0081", ".92"),
            (".40", ".50", ".0193", ".74"),
            (".50", ".70", ".0417", ".57"),
            (".70", "1.02", ".13", ".74"))
    prev = start
    for row in rows:
        l, r, d, gate = map(F, row)
        check(l == prev and r > l, "coverage")
        cap = outer_hi * (r - start) if r <= F(".70") else hi
        check(d >= cap, "density envelope")
        bounds(l, r, d, gate)
        prev = r
    check(prev == F("1.02"), "final endpoint")
    print("persistence rational bounds PASS")


if __name__ == "__main__":
    main()
