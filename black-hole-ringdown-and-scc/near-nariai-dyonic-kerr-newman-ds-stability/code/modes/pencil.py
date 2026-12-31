#!/usr/bin/env python3
"""Rational endpoint and slope checks for the affine detuning pencil."""
from fractions import Fraction as F


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


p, eps, k = map(F, ('.0201', '.0065', '.21'))
t = p*F('.45')


def margins(j, branch):
    """Affine on each named interval. Signs are taken from the initial reference."""
    if branch == 'low-':
        e = F('2.016')
        sign = -1
    elif branch == 'low+':
        e = F('2.84')
        sign = 1
    elif branch == 'middle':
        e = F('2.84')+F('.9')*(j-2)
        sign = 0  # common bound for both signs
    elif branch == 'tail':
        e = j+F('.5')
        sign = 0
    else:
        raise ValueError(branch)
    d = F('.081')+F('.17')*j
    s = p*(F('1.25')+F('.35')*j)
    initial = ((e-d)/(1+eps)-s)/(1+t)
    if branch == 'low-':
        initial = (F('2.016')-F('.17')*j-s)/(1+t)
    fixed = (1-t)*initial-s
    match = (fixed-s)/(1+t)
    real = fixed-p*k*j
    if sign == -1:
        target = F('1.93')-F('.19')*j
    elif sign == 1:
        target = F('2.63')-F('.18')*j
    else:
        target = F('2.27')+F('.65')*(j-2)
    return {
        'initial sign': e-d-(1+eps)*s,
        'initial magnitude': initial,
        'fixed sign and propagation': fixed-s,
        'inverse': (F('.625') if sign == -1 else F('.45'))*match - 1,
        'azimuth': F('1.35')*match-j,
        'scaled detuning': F('1.05')*match-F('1.25')-F('.35')*j,
        'real and fixed': real-target,
    }


def main():
    check(F('2.016')**2 < F('4.06575'), 'unpaired reference')
    check(F('2.84')**2 < F('8.06575'), 'paired reference')
    check(F('1.344')*F('1.5') == F('2.016'), 'mass')
    check(F('.03')*F('.67') == p, 'frequency coefficient')
    check(eps+(1+eps)*t<1, 'sign coefficient')
    check(F('.21')*F('1.013')*F('1.0225') < k*F('1.04')**2, 'horizons')
    check(F('.03')*(F('.45')+F('1.05')) == F('.045'), 'detuning')
    for j in range(2,7):
        check((F('2.84')+F('.9')*(j-2))**2 < j*j+j+F('2.06575'), 'reference', j)
    check(F('.5')**2 < F('2.06575'), 'tail reference')
    for branch, lo, hi in [('low-',0,1), ('low+',0,1), ('middle',2,6), ('tail',6,None)]:
        start = margins(lo,branch)
        end = margins(hi if hi is not None else lo+1,branch)
        for key in start:
            check(start[key]>0, branch,lo,key,start[key])
            if hi is None:
                check(end[key]>=start[key], branch,'tail slope',key,end[key]-start[key])
            else:
                check(end[key]>0, branch,hi,key,end[key])
    print("PASS affine radial pencil. Both signs, all j, inverse, azimuth, detuning, fixed and real bounds.")


if __name__ == '__main__':
    main()
