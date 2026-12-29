"""Check the stored enclosures and the rational inequalities at chart boundaries."""
from fractions import Fraction as R
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]))
from replay import check, digest, receipt


def interval(text, n):
    match = re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-' + str(n), text)
    check(match, 'integer enclosure')
    lo, hi = [R(int(x), 10**n) for x in match.groups()]
    check(lo <= hi, 'ordered interval')
    return lo, hi


def anchors(source):
    r2 = root.parents[1] / 'r2'
    check(digest((r2/'data/intertwiner.tsv').read_bytes()) ==
          'bd3cc137c63bf099106bd565c66efc2543935222ace965f4a4911c1d0622ccbc', 'intertwiner')
    check(digest((r2/'results/modes.txt').read_bytes()) ==
          '0599f36a793f9b2edf4d02884426ba74502429776cbbe9feb6f05069d099bad7', 'anchor data')
    terms = []
    for line in (r2/'data/intertwiner.tsv').read_text().splitlines()[1:]:
        j, p, *powers, c = line.split()
        if int(p) == 0:
            t = R(c)
            terms.append('{' + ','.join([j, *powers, str(t.numerator), str(t.denominator)]) + '},')
    actual = source.split('const int rows[][9]={\n')[1].split('};')[0].splitlines()
    check(actual == terms, 'constant spin-map matrix')
    print(f'PASS spin-map constant coefficient with {len(terms)} terms')
    poly = source.split('const V coefficients[]={\n')[1].split('};')[0].strip().splitlines()
    coeffs = [list(map(R, re.findall(r'A\("([^"]+)"\)', row))) for row in poly]
    check(len(coeffs) == 8 and all(len(row) == 4 for row in coeffs), 'predictor')
    modes = (r2/'results/modes.txt').read_text().splitlines()
    for i in [7, 8]:
        line = modes[i].split()
        check(line[:3] == ['2', '0', str(int(i == 7))], 'R2 witness')
        lo, hi = interval(line[3], 25)
        if i == 8:
            check(lo <= R('.435') <= hi, 'right endpoint')
            lo = hi = R('.435')
        check(R('.434') <= lo <= hi <= R('.435'), 'anchor spin')
        x, y = 1000*lo-434, 1000*hi-434
        errs = []
        for coef, part in zip(zip(*coeffs), line[4:8]):
            # 0 <= x <= y <= 1, so monomials increase.
            lower = sum(min(a*x**k, a*y**k) for k, a in enumerate(coef))
            upper = sum(max(a*x**k, a*y**k) for k, a in enumerate(coef))
            u, v = interval(part, 25)
            errs.append(max(abs(upper-u), abs(v-lower)))
        check(sum(errs[:2]) < R('1e-14') and sum(errs[2:]) < R('6e-14'), 'R2 tube inclusion')
    print('PASS R2 orbit and .435 root enclosures inside the predictor tube')


def verify():
    rows = receipt(root, 'branch', list(map(str, range(25))))
    endpoints = [R('.434') + k*R('.00004') for k in range(26)]
    check(endpoints[-1] == R('.435'), 'right endpoint')
    for i, line in enumerate(rows):
        check(len(line) == 9 and line[0] == str(i), 'panel key')
        ctr, beta, slope, spinmap, wedge, q, res, j = [interval(t, 12) for t in line[1:]]
        check(ctr[0] <= (endpoints[i]+endpoints[i+1])/2 <= ctr[1] and ctr[1]-ctr[0] <= R('2e-12'), 'panel center')
        check(R('.482186') < beta[0] and beta[1] < R('.482234'), 'damping')
        check(R('.01703') < slope[0] and slope[1] < R('.01721'), 'slope')
        check(spinmap[0] > R('.161') and wedge[0] > R('.0000233'), 'interior and spin map')
        check(q[1] < R('.003') and res[1] < R('.002') and j[0] > 1000, 'contraction and simplicity')
    print('PASS 25 paired uniform panels on [.434,.435], slope, sub-half damping and incoming exterior-to-interior wedge')
    anchors((root/'cert/branch.cpp').read_text())


if __name__ == '__main__':
    verify()
