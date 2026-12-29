"""Offline (s,l,m,n)=(-2,2,2,0) external checks. See REPORT §6 for provenance."""
if not __debug__:
    raise RuntimeError("Assertions required")

import json
import subprocess
import sys
from math import prod
from damped import C, R, ctx, fixed, newton, up

# Cook, doi:10.5281/zenodo.2650358, KerrQNM_00.h5, /n00/m+02/{2,2,0}.
# Zero-based rows 0 and 990, columns 1:3. Exact binary64 values expressed
# as signed significands in units of one last place, without native floats.
COOK = {
    '0': ((6731470634815995, 54), (-6410410428587316, 56)),
    '0.99': ((7844303706724347, 53), (-8471213027967581, 58)),
}

# Same dataset, rows 1008:1020, columns 0:3, shortest round-trip decimals.
# Spin is the intended decimal grid value. The archive skips 0.9999.
NEAR = (
    ('0.999625', '0.9725684884689201', '-0.006599105176652018'),
    ('0.9996875', '0.9749078015051105', '-0.006043369545214956'),
    ('0.99975', '0.9775064252006098', '-0.005424459410836617'),
    ('0.9998125', '0.9804701853609662', '-0.004716577368584969'),
    ('0.99984375', '0.9821460852379348', '-0.004315356328428562'),
    ('0.999875', '0.9840054480904776', '-0.0038694275183756115'),
    ('0.99990625', '0.9861231248046504', '-0.0033605524664073053'),
    ('0.999921875', '0.9873192134697784', '-0.00307267053974506'),
    ('0.9999375', '0.9886450785180417', '-0.0027531654631150018'),
    ('0.999953125', '0.9901536590648564', '-0.0023891354387926777'),
    ('0.9999609375', '0.9910050270100609', '-0.0021834621153835137'),
    ('0.99996875', '0.991948181123145', '-0.0019554174396528255'),
)


def interpolate(rows):
    # Lagrange in log(1-a). This is an empirical comparison only.
    x = R('0.0001').log()
    nodes = [(1-R(a)).log() for a, _, _ in rows]
    assert nodes[-1] < x < nodes[0]
    weights = [prod((x-z)/(y-z) for j, z in enumerate(nodes) if j != k)
               for k, y in enumerate(nodes)]
    assert sum(map(abs, weights)) < 2
    return sum(l*C(re, im) for l, (_, re, im) in zip(weights, rows))


def solve(spin, seed):
    b = (1-R(spin)**2).sqrt()
    X = [C(*seed[j:j+2]) for j in (0, 2, 4)]
    for _ in range(6):
        X, _ = newton(lambda Y: fixed(2, b, Y, 150, 26), X, R('1e-16'))
    # Re-evaluate the angular, characteristic and connection residuals
    # at greater depth. A separate Leaver test encloses the physical root.
    residual = max(up(v) for v in fixed(2, b, X, 180, 31))
    assert residual < R('1e-30'), (spin, residual)
    print('QNM 220 a='+spin, X[0].str(24), 'max residual', residual.str(4))
    return X[:2]


def run():
    old = ctx.prec
    try:
        ctx.prec = 256
        roots = {
            '0': solve('0', ('.374', '-.089', '4', '0', '.23', '.23')),
            '0.99': solve('0.99', ('.871', '-.029', '1.12', '.118', '.083', '1.69')),
            '0.9999': solve('0.9999', ('.986', '-.0035', '.605', '.015', '.009', '2.012')),
        }
        w = roots['0'][0]
        ref = C('0.3736716844', '-0.0889623157')
        assert abs(w.real-ref.real) < R('5e-11') and abs(w.imag-ref.imag) < R('5e-11')
        # Berti's s2l2.dat, n=0: 2M Re(w), positive damping, reported error.
        assert abs(2*w-C('0.7473433688360838', '-0.1779246313778714')) < R('0.1692e-12')
        print('Schwarzschild 0.3736716844 - 0.0889623157i rounding and Berti error checked')
        for spin, values in COOK.items():
            w = roots[spin][0]
            for x, (n, p) in zip((w.real, w.imag), values):
                assert abs(x*2**p-n)+R('1e-22')*2**p < R(1)/2
            print('Cook a='+spin, 'both components round to archived binary64')
        for row, seed in [(NEAR[5], ('.984', '-.0039', '.61', '.017', '.011', '2.01')),
                          (NEAR[6], ('.986', '-.0034', '.604', '.014', '.009', '2.014'))]:
            error = abs(solve(row[0], seed)[0]-C(*row[1:]))
            assert error < R('1e-12'), error
            print('Cook direct a='+row[0], 'absolute difference', error.str(6))
        w = roots['0.9999'][0]
        for rows in (NEAR[1:-1], NEAR):
            error = abs(w-interpolate(rows))
            assert error < R('1e-12'), error
            print('Cook interpolation a=0.9999', len(rows), 'nodes, absolute difference', error.str(6))
        # Berti's n1l2m2.dat. Report disagreements without treating these
        # lower-accuracy digits as targets or silently increasing tolerance.
        for spin, ref in [('0.99', C('0.8708926587', '-0.02939042421')),
                          ('0.9999', C('0.9856736499', '-0.003469008971'))]:
            print('Berti a='+spin, 'QNM minus archive', (roots[spin][0]-ref).str(7))
        centers = {a: [x.str(45, radius=False) for z in pair for x in (z.real, z.imag)]
                   for a, pair in roots.items()}
        sys.stdout.flush()
        subprocess.run([sys.executable, '-B', 'replay.py', 'benchmark'],
                       input=json.dumps(centers), text=True, check=True)
    finally:
        ctx.prec = old
