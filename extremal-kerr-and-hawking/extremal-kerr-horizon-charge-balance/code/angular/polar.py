"""Numerical cross-check of the two rate integrals before polynomial reduction."""
import csv
from decimal import Decimal, localcontext
from math import comb, cos, fsum, pi, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / 'data'


def quadrature(n):
    """Gauss–Legendre nodes and weights by the three-term recurrence."""
    for j in range(n):
        x = cos(pi*(j + .75)/(n + .5))
        for _ in range(12):
            p, q = 1, x
            for k in range(2, n+1):
                p, q = q, ((2*k-1)*x*q - (k-1)*p)/k
            dq = n*(p-x*q)/(1-x*x)
            if abs(q/dq) < 2e-16:
                break
            x -= q/dq
        else:
            raise ArithmeticError('Legendre iteration')
        yield x, 2/((1-x*x)*dq*dq)


def profile(m, degree, energy, nodes):
    """Taylor solution of the polar ODE with endpoint weights removed.

    Use the supplied trial energy. Cancel a high Taylor coefficient between
    the two fundamental solutions, then normalize and fix the Jacobi phase.
    """
    a, d = abs(m-2), m+2
    b = (a+d)//2
    order = degree - b

    def series(index):
        y = [Decimal(1-index), Decimal(index)]
        for k in range(72):
            v = ((b+k)*(b+k+1)-energy)*y[k] + (a-d)*(k+1)*y[k+1]
            if k >= 1:
                v -= 2*m*y[k-1]
            if k >= 2:
                v -= m*m*y[k-2]/4
            y.append(v/((k+1)*(k+2)))
        return y

    with localcontext() as ctx:
        ctx.prec = 108
        p, q = series(0), series(1)
        j = max((-1, -2), key=lambda k: abs(p[k]) + abs(q[k]))
        coeffs = [float(q[j]*v - p[j]*w) for v, w in zip(p, q)]

    def jacobi(x):
        return sum(comb(order+a, k)*comb(order+d, order-k) *
                   ((x-1)/2)**(order-k)*((x+1)/2)**k for k in range(order+1))

    values = []
    for x, w in nodes:
        value = 0
        for c in reversed(coeffs):
            value = value*x + c
        values.append((w*(1-x)**a*(1+x)**d, value, jacobi(x)))
    norm = sqrt(fsum(w*v*v for w, v, j in values))
    phase = fsum(w*v*j for w, v, j in values)
    if not norm or abs(phase) < norm*1e-4:
        raise ArithmeticError('polar phase')
    return [(v if phase > 0 else -v)/norm for v in coeffs]


def fields(u, m, basis, coeffs):
    """Evaluate the angular jets, Codazzi relation and both Bianchi legs."""
    Q, sigma = 1-u*u, 1+u*u
    W = sqrt(Q/2)
    z, t = 1-1j*u, 1+1j*u
    p = p1 = p2 = p3 = 0
    for v in reversed(coeffs):
        p3, p2, p1, p = p3*u + 3*p2, p2*u + 2*p1, p1*u + p, p*u + v
    a, d = abs(m-2)/2, abs(m+2)/2
    w = (1-u)**a*(1+u)**d/z**(3*basis)
    h = -a/(1-u) + d/(1+u) + 3j*basis/z
    h1 = -a/(1-u)**2 - d/(1+u)**2 - 3*basis/z**2
    h2 = -2*a/(1-u)**3 + 2*d/(1+u)**3 - 6j*basis/z**3
    X = w*p
    X1 = w*(p1+h*p)
    X2 = w*(p2+2*h*p1+(h1+h*h)*p)
    X3 = w*(p3+3*h*p2+3*(h1+h*h)*p1+(h2+3*h*h1+h**3)*p)
    c = 2*u-m*sigma/2
    g = -Q*X1+c*X
    g1 = -Q*X2+(2*u+c)*X1+(2-m*u)*X
    g2 = -Q*X3+(4*u+c)*X2+(6-2*m*u)*X1-m*X
    Y = -g/(2*W)
    Y1 = -(g1+u*g/Q)/(2*W)
    Y2 = -(g2+2*u*g1/Q+(1+2*u*u)*g/Q**2)/(2*W)
    # P = (bar-delta + 2 alpha + 4 pi) Y + 3 t X / z^3.
    A = -W/z
    B = (m*sigma-2*u)/(4*W*z)
    C = 6j*W/z**2
    F = 3*t/z**3
    P = A*Y1 + (B+C)*Y + F*X
    P1 = (A*Y2 + (A*(-u/Q+1j/z)+B+C)*Y1 +
          ((2*m*u-2)/(4*W*z)+B*(u/Q+1j/z)+C*(-u/Q+2j/z))*Y +
          F*X1 + (3j/z**3+3j*F/z)*X)
    radial = -sigma/2*((-W*P1-m*sigma*P/(4*W))/t+(u/(W*t)+1j*W/sigma)*P)
    source = (-W*Y1-m*sigma*Y/(4*W))/t+(u/(2*W*t)-1j*W/t**2)*Y
    return t*X, Y, source, radial


def evaluate(left, right, nodes):
    raw = correction = 0j
    for (x, y, s, r), (a, b, d, f), (u, w) in zip(left, right, nodes):
        z, Q = 1-1j*u, 1-u*u
        raw += w*Q*(1+u*u)*z**4*(2*(x*d+a*s)+6*y*b)
        correction += w*Q*z**7*(y*f+b*r)
    return sqrt(15)*raw/32, sqrt(15)*correction/24


def compare():
    nodes = list(quadrature(72))
    samples = {}
    for trial in (DATA / 'witness.txt').read_text().splitlines():
        m, l, guess = trial.split()
        m, l = int(m), int(l)
        p = profile(m, l, Decimal(guess), nodes)
        q = [(-1)**(k+l-max(m, 2))*c for k, c in enumerate(p)]
        for tag in (0, 1):
            for j, v in ((m, p), (-m, q)):
                samples[tag, j, l] = [fields(u, j, tag, v) for u, w in nodes]
    errors = []
    with (DATA / 'catalog.csv').open() as stream:
        for row in csv.DictReader(stream):
            tag, m, l, k = (int(row[key]) for key in ('basis', 'm', 'ell', 'k'))
            x, y = evaluate(samples[tag, m, l], samples[tag, -m, k], nodes)
            for key, value in (('raw', x), ('correction', y), ('completed', x+y)):
                target = complex(float(row[key+'_re']), float(row[key+'_im']))
                errors.append(abs(value-target))
    if len(errors) != 630 or not all(err < 1e-9 for err in errors):
        raise ArithmeticError(('angular comparison', len(errors), max(errors)))
    print('Polar ODE and unreduced Bianchi integrals, maximum absolute difference',
          f'{max(errors):.3g} over {len(errors)} complex numbers.')


if __name__ == '__main__':
    compare()
