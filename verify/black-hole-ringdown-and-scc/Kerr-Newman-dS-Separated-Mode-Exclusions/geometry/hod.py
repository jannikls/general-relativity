"""Compare the coupled enclosures with the fundamental Hod damping scale."""
from fractions import Fraction as F
from pathlib import Path
import re

if not __debug__:
    raise SystemExit("Run without Python optimization")

ROOT = Path(__file__).resolve().parents[1]
b = F(63, 64)
d = -4 - b
C = (1 - d) / ((3 - b) * (b - d))


def beta_h(a):
    return C * (b*b + a*a) / (1 + a*a)


def derivative(a):
    return 2*C*a*(1 - b*b) / (1 + a*a)**2


def interval(token):
    m = re.fullmatch(r"\[(-?\d+),(-?\d+)\]e-(\d+)", token)
    assert m, token
    l, r, exponent = map(int, m.groups())
    assert l <= r
    return F(l, 10**exponent), F(r, 10**exponent)


def rows(relative):
    return [line.split() for line in (ROOT / relative).read_text().splitlines()]


# The derivative has the sign of a. Its derivative has the sign of 1 - 3a^2.
lo, hi = F(".434"), F(".435")
assert C > 0 and 0 < b < 1 and 0 < lo < hi and 3*hi**2 < 1
assert F(".484444") < beta_h(lo) < beta_h(hi) < F(".484454")
assert F(".00947") < derivative(lo) < derivative(hi) < F(".00949")

panels = rows("r3/coupled/results/branch.txt")
half = F(".00002")
assert len(panels) == 25 and lo + 2*half*len(panels) == hi
for j, row in enumerate(panels):
    assert int(row[0]) == j
    a0, a1 = interval(row[1])
    assert a0 <= lo + (2*j+1)*half <= a1
    low, high = interval(row[2])
    s0, s1 = interval(row[3])
    assert F(".482186") < low <= high < F(".482234")
    assert derivative(hi) < F(".01703") < s0 <= s1 < F(".01721")
    assert F(".00221") < beta_h(lo) - high <= beta_h(hi) - low < F(".002268")

# Each individual box is independent. The orbit spin uses its full enclosure.
modes = rows("r2/results/modes.txt")
assert len(modes) == 10
orbit = interval(rows("r3/results/rate.txt")[0][1])
for j, a in enumerate((F(".33"), F(".35"), F(".40"), None, hi), start=4):
    row = modes[j]
    assert row[:3] == ["2", "0", str(int(a is None))]
    a0, a1 = interval(row[3])
    low, high = interval(row[8])
    assert 0 < a0 <= a1
    assert 0 < beta_h(a0) - high <= beta_h(a1) - low < F(".0035")
    if a is None:
        assert a0 <= orbit[0] <= orbit[1] <= a1
        assert F(".48444814") < beta_h(a0) <= beta_h(a1) < F(".48444815")
        assert F(".48220842") < low <= high < F(".48220843")
    else:
        assert a0 <= a <= a1

print("Hod comparison passed for modes 4-8 (zero-based) and all 25 panels, including slopes")
