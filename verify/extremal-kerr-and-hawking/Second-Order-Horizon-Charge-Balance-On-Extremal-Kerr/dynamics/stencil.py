"""Odd least-squares normal equations for the 37-node time derivative."""
from fractions import Fraction


def coefficients():
    nodes = range(1, 19)
    powers = range(1, 13, 2)
    a = [[Fraction(2 * sum(j**(p + q) for j in nodes)) for q in powers]
         + [Fraction(int(p == 1))] for p in powers]
    for h in range(len(a)):
        a[h] = [x / a[h][h] for x in a[h]]
        for j in range(len(a)):
            if j != h:
                a[j] = [x - a[j][h] * y for x, y in zip(a[j], a[h])]
    weights = [sum(row[-1] * j**p for row, p in zip(a, powers)) for j in nodes]
    for p in powers:
        if 2 * sum(w * j**p for j, w in zip(nodes, weights)) != int(p == 1):
            raise ArithmeticError("derivative moment")
    return weights
