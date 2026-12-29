"""Offline angular and symbolic record checks. Use only the Python standard library."""
from hashlib import sha256
from itertools import permutations
from math import cos, fsum, pi, sin, sqrt
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
UNIT = 10**54
ORDERS = range(7)
EXTRA = {(m, l) for m in (0, 2) for l in (8, 16, 32, 64, 96)}
EXTRA |= {(l, l) for l in (8, 12, 16, 24, 32, 48, 64)}
DEGREES = {m: range(max(2, m), 7) for m in ORDERS}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def scaled(value):
    """Integer in units of one last printed place."""
    check(re.fullmatch(r'-?(0|[1-9][0-9]*)\.[0-9]{54}', value), value)
    return int(value.replace('.', ''))


def transcripts():
    log = (DATA / 'identities.txt').read_text()
    for part in ('exact quadratic NP remainder', '-51*sqrt(15)/35',
                 'Codazzi and first Bianchi transport, arbitrary m PASS',
                 'radial Bianchi and both polynomial reductions PASS',
                 'ell=2 m=0 -10*sqrt(15)/143 2*sqrt(15)/819 -11/315 PASS',
                 'first variation of null normal and orthogonality PASS'):
        check(part in log, part)
    lift = ''.join(line[3:] for line in log.splitlines(True) if line.startswith('py '))
    check(lift == (HERE / 'connection.py').read_text(), 'generated connection')
    digest = sha256((DATA / 'proof.txt').read_bytes()).hexdigest()
    pair = (DATA / 'pair.txt').read_text().splitlines()
    check(len(pair) == 5 and '-O2' in pair[0] and '-ftrapv' in pair[1] and
          '-fsanitize=address,undefined' in pair[1], 'build flags')
    check(pair[2:] == [digest + '  ' + name for name in
                       ('release.out', 'sanitize.out', 'output')], 'paired checksums')
    print('Symbolic transcript, generated connection and recorded build hashes pass.')


def read_records():
    main = [line.split() for line in (DATA / 'proof.txt').read_text().splitlines()]
    extra = [line.split() for line in (DATA / 'extra.txt').read_text().splitlines()]
    check(all(row[0] in ('W', 'G', 'B', 'L') for row in main), 'main tags')
    check([row[0] for row in extra] == ['W', 'A', 'A'] * len(EXTRA), 'extra tags')
    table = {tag: {} for tag in 'WGBLA'}
    for tag, *fields in main + extra:
        n, width = {'W': (2, 3), 'G': (3, 1), 'B': (4, 7),
                    'L': (3, 1), 'A': (4, 7)}[tag]
        key = tuple(map(int, fields[:n]))
        check(key not in table[tag] and len(fields) == n + width, (tag, key))
        table[tag][key] = tuple(map(scaled, fields[n:]))
    head = 'basis,m,ell,k,raw_re,raw_im,correction_re,correction_im,completed_re,completed_im,modulus'
    for name, tag, titles in [
        ('catalog', 'B', head), ('asymptotics', 'A', head),
        ('eigenvalues', 'L', 'metric_tag,m,index,eigenvalue'),
        ('modes', 'W', 'm,ell,E,d,sqrt_abs_d')
    ]:
        csv = [titles] + [','.join(row[1:]) for row in main + extra if row[0] == tag]
        check((DATA / (name + '.csv')).read_text() == '\n'.join(csv) + '\n', name)
    modes = [(m, l) for m in ORDERS for l in DEGREES[m]]
    edges = {(m, l, k) for m, l in modes for k in DEGREES[m]}
    check(set(table['W']) == set(modes) | EXTRA, 'mode indices')
    check([tuple(map(int, r[1:3])) for r in main if r[0] == 'W'] == modes, 'mode order')
    check(set(table['G']) == edges, 'Gram indices')
    check(set(table['B']) == {(t, *e) for t in (0, 1) for e in edges}, 'pair indices')
    check(set(table['A']) == {(t, m, l, l) for t in (0, 1) for m, l in EXTRA}, 'extra indices')
    check(set(table['L']) == {(t, m, j) for t in range(3) for m in ORDERS
                              for j in range(len(DEGREES[m]))}, 'eigenvalue indices')
    return table, modes


def threshold(n):
    """Leading WKB comparison by midpoint quadrature after removing the endpoint root."""
    a = 2 * sqrt(3) - 3
    angles = ((j + .5) * pi / (2 * n) for j in range(n))
    action = fsum(a * cos(x)**2 * sqrt(6 + a + a*sin(x)**2)
                  / (1 - a*sin(x)**2) for x in angles)
    return 1 / (1 + action / (2 * n))


def energies(W, modes):
    trials = [line.split() for line in (DATA / 'witness.txt').read_text().splitlines()]
    check(len(trials) == len(modes), 'witness count')
    for (m, l), (order, degree, x) in zip(modes, trials):
        check((int(order), int(degree)) == (m, l), 'witness order')
        if m:
            check(re.fullmatch(r'[0-9]+\.[0-9]{80}', x), 'witness format')
            check(abs(int(x.replace('.', '')) - 10**26 * W[m, l][0]) + 10 < 5*10**25,
                  'witness and printed energy')
        else:
            check(x == str(l*(l+1)), 'spherical trial')
    for (m, l), (E, d, q) in W.items():
        check(E + d == (7*m*m - 1)*UNIT//4, 'angular discriminant')
        check(q > 0 and abs(q*q - abs(d)*UNIT) <= q + UNIT//2 + 1, 'weight root')
        if m == 0:
            check(E == l*(l+1)*UNIT, 'spherical energy')
    mu = threshold(256)
    check(abs(mu - threshold(128)) < 1e-14 and round(mu, 8) == .74398033, 'threshold')
    bad = [{(l, m) for m, l in modes if (m / (l + h) > mu) != (W[m, l][1] > 0)}
           for h in (0, .5)]
    check(bad == [{(4, 3)}, {(5, 4)}] and sum(W[key][1] > 0 for key in modes) == 7,
          'weight transitions')
    print('25 trial energies, 17 additional modes and both transition comparisons pass.')


def rates(B, A):
    flips, positive = set(), [0, 0]
    for rows in (B, A):
        for (t, m, l, k), row in rows.items():
            raw, imag, dr, di, x, y, norm = row
            check(abs(x - raw - dr) <= 1 and abs(y - imag - di) <= 1, 'completion')
            check(norm > 0 and abs(norm**2 - x*x - y*y) <= norm + abs(x) + abs(y) + 1,
                  'completed modulus')
            reverse = rows[t, m, k, l]
            check(all(row[j] == (-1)**(j+l+k) * reverse[j] for j in range(6))
                  and norm == reverse[6], 'reflection')
            if rows is B and t == 0 and l == k:
                if raw*x < 0:
                    flips.add((l, m))
                if m:
                    positive[0] += raw > 0
                    positive[1] += x > 0
    check(flips == {(2, 1), (3, 1), (4, 2), (5, 2), (5, 3), (6, 3)}, 'sign reversals')
    check(positive == [12, 10], 'positive-order signs')
    for t, minima in enumerate([{(2, 2, 2)}, {(2, 2, 6), (2, 6, 2)}]):
        smallest = min(row[-1] for key, row in B.items() if key[0] == t)
        check({key[1:] for key, row in B.items() if key[0] == t and row[-1] == smallest}
              == minima, 'minimum modulus')
    axial = B[0, 0, 2, 2]
    for value, n, d in ((axial[0], -10, 143), (axial[2], 2, 819)):
        check(value*n > 0 and ((2*abs(value)-1)*d)**2 < 60*(n*UNIT)**2
              < ((2*abs(value)+1)*d)**2, 'axial value')
    check(abs(315*axial[2] + 11*axial[0]) <= 163, 'axial ratio')
    reductions = [100*(1 - abs(B[0, m, m, m][4]/B[0, m, m, m][0])) for m in range(2, 7)]
    check([round(x, 2) for x in reductions] == [83.61, 91.36, 93.82, 91.93, 85.96],
          'diagonal reductions')
    print('210 completed entries pass. Six of 25 signs change in the spheroidal list.')
    print('Magnitude reductions at degrees 2 through 6:', *(f'{x:.4f}%' for x in reductions))


def determinant_sign(matrix, error):
    """Exact Gaussian integer determinant and a component rounding error bound.

    The entry error in complex l1 norm is at most error/2 in the matrix units.
    For each permutation expand the product in perturbations. The product
    of (2*norm + error) minus the product of 2*norm bounds all nonconstant
    terms together, after scaling by 2**n.
    """
    n = len(matrix)
    real = imag = bound = 0
    for p in permutations(range(n)):
        inv = sum(p[j] > p[k] for k in range(n) for j in range(k))
        x, y = (-1)**inv, 0
        base = total = 1
        for j, k in enumerate(p):
            a, b = matrix[j][k]
            x, y = x*a - y*b, x*b + y*a
            norm = 2*(abs(a) + abs(b))
            base *= norm
            total *= norm + error
        real += x
        imag += y
        bound += total - base
    check(imag == 0 and (abs(real) << n) > bound, 'determinant sign ambiguous')
    return 1 if real > 0 else -1


def pencils(B, G, L):
    for m, expected in enumerate([3, 2, 2, 2, 1, 1, 0]):
        ids = DEGREES[m]
        check(all(G[m, j, k] == G[m, k, j] for j in ids for k in ids), 'Gram symmetry')
        for h in ids:
            sub = range(ids.start, h+1)
            gram = [[(G[m, j, k][0], 0) for k in sub] for j in sub]
            check(determinant_sign(gram, 1) == 1, 'Gram leading minor')
        for t in range(3):
            def sign(x):
                # Entries scaled by UNIT**2. Each real and imaginary component
                # of the pairing and each real Gram entry has half-unit uncertainty.
                def entry(j, k):
                    g = G[m, j, k][0] if t == 2 else UNIT*int(j == k)
                    a, b = B[min(t, 1), m, j, k][4:6]
                    s = UNIT * (-1)**(k - ids.start)
                    return s*a - x*g, s*b
                return determinant_sign([[entry(j, k) for k in ids] for j in ids],
                                        2*UNIT + (abs(x) if t == 2 else 0))
            roots = [L[t, m, j][0] for j in range(len(ids))]
            check(sum(x > 0 for x in roots) == expected, 'signature')
            step = 10**5  # 10^-49 in unscaled units
            for j, x in enumerate(roots):
                check(abs(x) > step and (not j or x > roots[j-1] + 2*step), 'root spacing')
                check(sign(x - step) != sign(x + step), 'eigenvalue bracket')
    print('21 Hermitian pencils and 75 disjoint determinant brackets pass.')


def high_modes(B, A):
    for t, target in enumerate([-27/128, .5]):
        for m in (0, 2):
            ratio = A[t, m, 96, 96][4] / UNIT / (96*97)**2
            check(abs(ratio / (sqrt(15)*target/96) - 1) < .02, 'fixed-order sample')
        row = A[t, 64, 64, 64]
        check(abs(row[2] / row[0] * 60/64**2 - 1) < .12, 'ground sample')
    seen = []
    for line in (DATA / 'split.txt').read_text().splitlines():
        order, *v = line.split()
        m = int(order)
        b, e, c, q = map(scaled, v)
        check(b < 0 and abs((e+c)*UNIT - b*q) <= UNIT + (abs(b)+abs(q))//2 + 1, 'split')
        if m <= 6 or (m, m) in EXTRA:
            row = (B if m <= 6 else A)[0, m, m, m]
            check(row[0] == b and abs(row[2] - e - c) <= 1, 'split overlap')
        check(q != 0 and (q > 0) == (m >= 12), 'relative sign')
        seen.append(m)
    check(seen == [*range(2, 13), 16, 24, 32, 48, 64], 'split coverage')
    print('34 higher-degree entries and 16 ground-branch decompositions pass.')


if __name__ == '__main__':
    transcripts()
    tables, main = read_records()
    energies(tables['W'], main)
    rates(tables['B'], tables['A'])
    pencils(tables['B'], tables['G'], tables['L'])
    high_modes(tables['B'], tables['A'])
    sys.path.insert(0, str(HERE))
    import polar
    polar.compare()
