"""Check the stored enclosures and the rational inequalities at chart boundaries."""
from fractions import Fraction as R
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]))
from replay import check, digest, receipt


def glue():
    b = R(63, 64)
    d = -4 - b
    H = d*d - 4*b - 3
    C = 3*b + d*(4*b + 3)
    a, W, G = R('.435'), R('.19'), R('.0028')
    xi = 1 + W/H
    check(a*a < W and a*xi < R('.44') and 1/xi > R('.98'), 'spin bounds')
    check((1-b)*(3-b)*(b-d)/(4*b*b*H) + (1+W)*R("1e-8") < G, 'normalized damping')
    check(-12*(H-R('1.8'))-6*C == -R(18033, 5120), 'unique stationary point')
    check(R(83, 100)-R(1, 3) < R(1, 3)-1/d, 'right disk')
    check((R(1, 3))/(R('.83')-R(1, 3)) > R(2, 3), 'pole at y = 0')
    check(R('.13')/(1+R('.13')**2) > R(1, 8), 'all prograde t/m')
    check(min(m*du for m, du in enumerate(map(R, ['.031', '.016', '.011', '.009']), start=1)) > R('.03'), 'absolute detuning')
    check(R('.30')*R('.1')/(R('.9')+R('.30')**2) > R('.03'), 'detuning at high spin')
    check(9*64 + 250 + 46*8 + 2*64 + W < 1350, 'prograde upper k')
    check(4 > 2*(W+R('.9')), 'small shift lower k')
    check(1-(W*xi/(R('.59')+W))**2*xi > R('.9')**2, 'angular surplus')
    x = R(100, 3)
    check(R('.050')*20 == 1 and 3*R('.030')*20 > 1, 'retrograde tau')
    check(W+x*R('.44') < 15 and 5*R('.44')**2 < 1, 'retrograde shift and lower k')
    check(9*400 + 250 + 46*x + 2*x*x + W + 2*x*R('.44') < 7800, 'retrograde upper k')
    check(R('.22')*(2+R('.22')**2) > 20*G and R('.22')*(2+R('.22')**2)*R('.1') > 8*G, 'decay')
    check(xi < R('1.011') and R('.90')-2*W-3*W*W > 0, 'residual chart monotonicity')
    for threshold, spin, gap in [('.90','.30','.030'),('.97','.30','.009'),('.97','.435','.010')]:
        h, z = R(threshold), R(spin)
        check((1-h)*z*R('1.011')/((h+z*z)*(1+z*z)) < R(gap), 'residual chart circle')
    t0 = min(2*R('.13')/(1+R('.13')**2)+R('.030'), R('.30')/(1+R('.30')**2))
    t1 = 2*R('.30')/(1+R('.30')**2)
    check(t0 > R('.2752') and 1/(2*t0) < 1/(2*R('.2752')) < R('1.83') and 1/(2*t1) < R('.92'), 'residual frequencies')
    print('PASS exact shift, angular, detuning, contour and join bounds')


def verify():
    glue()
    batches = {
        'near': list(map(str, range(30))),
        'backward': [f'{side} {i}' for side in range(2) for i in range(64)],
        'pro': [f'{side} {i}' for i in range(55) for side in range(2)]
    }
    for name, jobs in batches.items():
        table = receipt(root, name, jobs)
        stride = 16 if name == 'near' else 8
        cells = arcs = 0
        for line, job in zip(table, jobs):
            check(line[:-stride] == job.split(), name + ' key')
            counts = list(map(int, line[-stride:]))
            if name == 'near':
                for n, z in zip(counts[::2], counts[1::2]):
                    check(n > 0 and 512*n <= z <= 8192*n and z % 512 == 0, 'circle mesh')
                    cells += n
                    arcs += z
            else:
                check(min(counts) >= 513, 'spiral mesh')
                cells += sum(counts)
        check((cells, arcs) == {'near': (1564, 820736), 'backward': (559111, 0), 'pro': (967722, 0)}[name], 'accepted cells')
        report = f', {arcs} arcs' if arcs else ''
        print(f'PASS retro/{name} with {len(jobs)} release/sanitized jobs, {cells} cells{report}')


if __name__ == '__main__':
    verify()
