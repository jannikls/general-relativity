"""Coefficient formulas shared by the SymPy, Arb and Taylor-model paths."""


def radial_parameters(m, b, w, A, a, i):
    t = 2*i*w
    p = -6*b-2*i*(2*w*(1-b)-a*m)
    u = 4-A-(w*a)**2+2*m*a*w-5*t*(1-b)+t*p
    return t, 2*b, p, u


def diagonal(k, t, d, u):
    return k*(k+5-2*t-d*t)+u


def coupling(t, d, p, j, s):
    """Ascending coefficients of y^4 U(j+s/y-1) L(j+s/y), omitting zero."""
    H = j*(j-2*t)
    f = p+d-d*j
    return (-s*d*t, t*(f-d*(2*j-2*t)), s*t*((2*j-2*t)*f-d*H), t*H*f)


def angular_parameters(m, c, A):
    return 4-A-c*c-2*(m+1)*c, 5-4*c


def angular_row(k, m, c, V, Z):
    return -2*(k+1)*(k+3+m), k*k+Z*k+V, 2*c*k
