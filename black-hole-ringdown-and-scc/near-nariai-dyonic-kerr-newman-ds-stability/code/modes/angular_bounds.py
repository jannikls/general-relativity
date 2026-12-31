#!/usr/bin/env python3
"""Exact serial certificate for the rotated charged angular operator."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt

def require(test, *args):
    if not test:
        raise ArithmeticError(args)

def lagrange(n):
    # Bernstein coefficients of the Lagrange polynomials at i/n.
    matrix = []
    for i in range(n+1):
        p = [F(1)]
        for j in range(n+1):
            if j != i:
                q = [F(0)] * (len(p)+1)
                for k,v in enumerate(p):
                    q[k] -= j*v/(i-j)
                    q[k+1] += n*v/(i-j)
                p = q
        matrix.append([sum(p[k]*F(comb(j,k),comb(n,k)) for k in range(j+1))
                       for j in range(n+1)])
    return matrix

def bernstein(fn, box):
    deg = (5,4,5)
    keys = list(product(*(range(n+1) for n in deg)))
    data = {k: fn(*(a+(b-a)*F(i,n) for i,n,(a,b) in zip(k,deg,box))) for k in keys}
    for l,n in enumerate(deg):
        mat = lagrange(n)
        data = {k: sum(data[k[:l]+(i,)+k[l+1:]]*mat[i][k[l]] for i in range(n+1))
                for k in keys}
    return min(data.values())

def lower(x,A):
    y = A-F('.04')
    return F('1.807')+18*y+130*y*y+2*(F('.22')-x)

def poly(x,c,A):
    d = 1+x+c
    D = 1+x+x*x+c*d+A
    Y = x*c*d-A*D
    N = (1+x)*(x+c)*(1+c)
    return N*N-4*D*Y*lower(x,A), 16*D*Y-N*N, Y

def geometry():
    faces = [F(1),F('1.1'),F('1.3'),F('1.6'),F('2.1')]
    for c0,c1 in zip(faces,faces[1:]):
        box = [(F('.16'),F('.22')), (c0,c1), (F('.04'),F('.0576'))]
        for j in range(3):
            b = bernstein(lambda x,c,A: poly(x,c,A)[j], box)
            require(b>0, 'geometry', j,c0,c1,b)
    print("PASS angular geometry, 12 Bernstein prisms. 1.807+18y+130y²+2(.22−x) < (M/Q)² < 4.")

def split(lo,hi,n):
    a,b = F(lo), F(hi)
    return [(a+i*(b-a)/n, a+(i+1)*(b-a)/n) for i in range(n)]

def sqrt_up(w):
    scale = 10**8
    return F(1+isqrt(scale**2*w.numerator//w.denominator),scale)

def constants(name, boxes, bounds):
    max0,max1,maxa,maxc = map(F,bounds)
    count = 0
    for (x,X),(c,C),(A,B) in product(*boxes):
        z = A/(1+X+X*X+C*(1+X+C)+A)
        b = B/(1+x+x*x+c*(1+x+c)+B)
        u = lower(X,A)-1
        n = sqrt_up(u+1)
        require(n*n >= u+1 > F('1.344')**2 and u>F('.8'), 'nu', u)
        require(0<z<=b<2*maxa<=F('.017'), 'alpha', b)
        p = z/(u+z+z/u)
        H = u+p
        L = u+z+2*p
        D = u+2*z+3*p
        rh = (1+b)*(B/(1+B)+b/H)/L
        E1 = max((B-z)/(1+B)+2*rh, 2*n*rh)
        E0 = b*(n/H+max(3*(F(1,2)+1/H),3*n/H,F(3,2)))
        cw2 = B*(1+4*(1+1/(H+z))/D)
        require(E0<max0 and E1<max1 and cw2<maxc**2,
                name, count, E0, E1, cw2)
        count += 1
    print(f"PASS {name} angular constants, {count} rational boxes. E0, E1, alpha/2, c_omega below", *bounds)

def gaps():
    require(F("1.807")*9/4-2==F("2.06575"), "spherical radicand")
    for ell, bound in [(1,"1.739"),(2,"2.38"),(3,"3.11")]:
        require((F("1.0085")*F(bound)+F(".088")+F(".174")*ell)**2
                < ell**2+ell+F("2.06575"), "gap", ell)
    require(F(".819")*F("1.0085")+F(".174") < 1 and
            F(".408")*F("1.0085")+F(".088") < F(".5"), "slope")
    print("PASS angular gap arithmetic")

if __name__ == '__main__':
    geometry()
    constants("A with limit", [split(".16",".22",4),split("1","2.1",4),split(".04",".0576",128)],
              [".088",".174",".0085",".685"])
    constants("narrow", [split(".21",".22",3),split("1","1.03",2),split(".04",".0441",100)],
              [".081",".17",".0065",".67"])
    gaps()
