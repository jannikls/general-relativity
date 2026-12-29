#!/usr/bin/env python3
"""Verify the three bivariate polynomial inequalities used in the dual current.

Run with python3 -B alternative.py. The coefficients are ordinary integers.
The variables x and y stand for r_-/r_+ and r_c/r_+ - 1 respectively.
For each chart, test every coefficient after clearing the two positive
denominators. A positive constant term suffices for strict positivity when
all other coefficients are nonnegative and both chart variables are >= 0.
"""
from math import comb


class Polynomial:
    def __init__(self, terms):
        if isinstance(terms, int):
            terms = {(0, 0): terms}
        self.terms = {key: v for key, v in terms.items() if v}

    def __add__(self, other):
        if isinstance(other, int):
            other = Polynomial(other)
        out = self.terms.copy()
        for key, value in other.terms.items():
            out[key] = out.get(key, 0) + value
        return Polynomial(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-1) * other

    def __mul__(self, other):
        if isinstance(other, int):
            other = Polynomial(other)
        out = {}
        for (i, j), a in self.terms.items():
            for (k, l), b in other.terms.items():
                key = (i + k, j + l)
                out[key] = out.get(key, 0) + a * b
        return Polynomial(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError(n)
        result = Polynomial(1)
        for _ in range(n):
            result = result * self
        return result


def chart(name, poly, nx, ny, offset, bounded, expected):
    """Apply x=u/(1+u), and y=offset*v/(1+v) or y=offset+v."""
    if (max(i for i, j in poly.terms), max(j for i, j in poly.terms)) != (nx, ny):
        raise ArithmeticError(f"{name} has unexpected bidegree")
    out = [[0] * (ny + 1) for _ in range(nx + 1)]
    for (i, j), value in poly.terms.items():
        for k in range(i, nx + 1):
            a = value * comb(nx - i, k - i)
            if bounded:
                # y^j (1+v)^ny = offset^j v^j (1+v)^(ny-j).
                for l in range(j, ny + 1):
                    out[k][l] += a * offset**j * comb(ny - j, l - j)
            else:
                # The upper chart also covers y=v by taking offset=0.
                for l in range(j + 1):
                    out[k][l] += a * offset**(j-l) * comb(j, l)
    least = min(map(min, out))
    if least <= 0 or least != expected:
        raise ArithmeticError(f"{name} minimum {least}, expected {expected}")
    print(f"{name}  bidegree ({nx},{ny})  coefficients {(nx+1)*(ny+1)}  minimum {least}")


def main():
    x = Polynomial({(1, 0): 1})
    y = Polynomial({(0, 1): 1})
    c, d = 1 + y, 2 + x + y
    D = x*x + c*c + 1 + x + c + x*c
    J = (x + d)*(c - 1) + 3*(1 + d)*(c - x)
    E = 1 + x + 2*d
    positive = 5*D - J
    bracket = D*(2*x + d + x*d) - E*x*c
    for poly in (positive, bracket):
        if poly.terms.get((0, 0), 0) <= 0 or min(poly.terms.values()) <= 0:
            raise ArithmeticError("A factor in the event estimate failed")

    # Event estimate 5 - J/W > 50/(9C).
    P = 9*positive*d**2*bracket - 50*x*c*(1+d)**2*(x+d)**2*(c+d)
    chart("event   0<=y<=2", P, 8, 7, 2, True, 1296)
    chart("event      y>=2", P, 8, 7, 2, False, 9)

    # Bent phase estimates f/r > 1 and G f/r^2 > 12/5.
    H = d*(2*d - c) + x
    P1 = D**3*H**2 - 4*x*c*d*(x+d)**2*(1+d)**2*(c+d)**2
    P2 = 5*(1+x)*D**2*H - 24*x*c*d*(x+d)**2*(c+d)
    chart("bend f     y>=0", P1, 10, 10, 0, False, 1)
    chart("bend Gf 0<=y<=1", P2, 7, 6, 1, True, 270)
    chart("bend Gf    y>=1", P2, 7, 6, 1, False, 5)


if __name__ == "__main__":
    main()
