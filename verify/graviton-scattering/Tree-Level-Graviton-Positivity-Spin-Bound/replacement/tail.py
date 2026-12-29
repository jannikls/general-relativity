"""Rational comparisons for the uniform projection lemma and the amplitude.

Decimal literals inside Q(...) are exact input strings. Only integer and
rational operations enter the assertions, including exponential bounds.
"""
from fractions import Fraction as Q
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def exp_bounds(x):
    """Enclose exp(x) for nonnegative rational x using positive Taylor terms."""
    assert isinstance(x, (int,Q)) and x >= 0
    x = Q(x)
    term = total = Q(1)
    n = 64 + 2 * int(x)
    for k in range(1,n+1):
        term *= x/k
        total += term
    r = x/(n+1)
    assert r < 1
    return total, total + term*r/(1-r)

def upper(x):
    return exp_bounds(x)[1]

def lower(x):
    return exp_bounds(x)[0]

def geometric(p):
    """Sum p(j) 4^-j for j >= 0, deg p <= 6, by forward differences."""
    col = [p(j) for j in range(8)]
    total = Q(0)
    for i in range(7):
        total += Q(4,3**(i+1))*col[0]
        col = [v-u for u,v in zip(col,col[1:])]
    assert col == [0]
    return total

# Both all-plus polynomials, the cancellation of 1/w and 1/w^2 at
# infinity, and the elastic contact at w=0 after the light terms.
for c in [(Q(20,3),Q(-10,3),0),(Q(-25,3),Q(80,3),-15)]:
    assert 3*sum(c) == 10 and sum(a*v for a,v in enumerate(c,1)) == 0
assert sum(Q(v)/a for a,v in enumerate(c,1)) == 0
assert 2+1-7+4 == -1-7+2*4 == 0
assert 2+1+7-4//2 == 8
beta = Q(4,10**7)
zeta_upper = sum(Q(1,j**3) for j in range(1,11)) + Q(1,200)
assert zeta_upper < Q('1.21')
F = 2*Q('1.21')*128**3 + 8*beta**2
assert Q(1,10**14)/(128*F) > Q('1.5e-23')
print('PASS light coefficients, Regge cancellations, equal quartics, q comparison')

# Elementary bounds for the entire range n >= 33.
n = Q(33)
l0,l1 = Q('3.496'),Q('3.497')
assert upper(l0) < n < lower(l1)
assert upper(8) < 128*n and 128 < lower(Q('4.853'))
assert 128*(1+Q('4.853')/(1+l0)) < 267
assert (2+2/n)*upper(2) < 16
assert (2+6/n)*upper(4) < 128
# Central binomial estimates after squaring the successive ratio.
# (4j+2)^2 (c(j+1)+1) - 16(j+1)^2(cj+1) = (4c-16)j + (4c-12).
for c in [3,4]:
    for j in range(4):  # polynomial identity of degree at most three
        assert (4*j+2)**2*(c*(j+1)+1)-16*(j+1)**2*(c*j+1) == (4*c-16)*j+4*c-12
assert Q(3,4) > Q(6,8)**2
# Small S, tilted mass and comparison of exponents.
assert (163*165)/(4*128*n*8) < Q('.46')
assert Q(164*166,160**2) < Q('1.064')
assert Q('1.064')*440/1024 < Q('.46')
assert 2/(128*n*8) < Q('.01')
assert (1-Q('.46'))**2/Q('2.01')-Q('2.01')/36 > Q('.08')
assert Q('.08')**2/(32*6*267) > Q('1e-7')
assert (2+7/n)/(4*128) < Q('.01')
assert (2+6/n)/2 < 4*128
assert Q(1,2)-Q('2.01')/6 > Q('.16')
assert lower(Q('1.8')) > 6 and Q('.16')/6 > Q(1,40)
assert 203*205 < 2*128*n*8
assert Q(204*206,2*200**2) < Q('.53')
assert Q('.53')/4 < Q('.14')
assert 128**2 > 16**2*Q('.14')
assert Q(1,32*6*267*40**2) > Q('1e-8')
assert Q('6.6')*Q('.265')/128 < Q('.014')
print('PASS dense diagonal estimates')

# Absolute projections on the real interval.
assert geometric(lambda j:(j+3)**2*(j+2)**2*(j+1)**2) < 1033
assert geometric(lambda j:(j+2)**4*(j+1)**2) < 705
H = 1+l1
assert 2*H*(1/(4*l0**3)+4/(n-1)**2+1033/((n-1)*(n-2))**2) < Q('.098')
assert 200*H*(8/(l0-1)+16*705/(n-1)**2) < 13000
print('PASS geometric series and absolute projections')

# Bounds after the complex rotation.
eta = Q('.26')
assert (2+2/n)/8 < eta
un = (upper(eta)+1/lower(eta)-2)/4
assert un/eta**2 < Q('.252') and un < Q('.017')
assert Q('.252')/32 < Q('.008')
assert Q(1,2)-1/n-un > Q('.45')
assert (upper(eta/2)-1)/(eta/2) < Q('1.1')
assert 2*((upper(eta)-1)/(eta/2))**2 < Q('3.3')**2
assert upper(eta*4) < 3 and 2+un < Q('1.43')**2
assert (Q('1.43')*(1+un))**2 < 100
assert 3*(Q('1.43')/Q('.45'))**2 < 100
assert (1+Q('1.1')**2)**4 < 25
assert 25*(1+un+1/n**2)**2 < 100
assert (4+Q('3.3')**2)**2/16 < 100
assert 1+1/lower(4) < 4/upper(1)
assert 2+2/lower(1) < Q('2.74')
assert 2*Q('2.74')*Q('.252')/16 < Q('.087')
assert Q('.252')*257/32 < Q('2.03')
assert 2*4*100*2*256 == 409600
assert 409600*Q('2.03')**4 < 7000000
print('PASS rotation and near-endpoint estimate')

# Far region; pi < 22/7 and |t| <= 2 sqrt(u r (1+u/n)).
assert (2*Q(22,7))**2*(1+un)*256/255**2 < Q('.4')**2
assert Q(33,32)*Q(257,256) < lower(Q('.035'))
assert upper(Q('.69')) < 2
assert Q('.8')*(Q('.69')-Q('.035'))-Q('.4') > Q('.69')/8*Q(256,255)
assert (Q('.035')/2+Q('.4'))*4 < 2
tau = Q('.4')/3
assert 1+Q(3,8)*(1+tau**2)+tau+Q(257,256)/lower(1) < 2
assert l0/8 > Q('.09')*H and H**2 < n
assert Q('.69')/4 > Q(1,6)
I = sum(comb(4,k)*2**k*factorial(k)*Q(100,9)**(k+1) for k in range(5))
II = sum(comb(4,k)*2**k*factorial(k+1)*6**(k+2) for k in range(5))
assert I+II < 10**9
assert 400*upper(4)*10**9 < 3000000*441**6
print('PASS off-endpoint product and Haar integral')

assert Q(7,441) < Q('.146')
assert 10**15*441**7 < 410000*lower(Q('.146')*440)
assert 1-beta**2*(1+13000*10**7) > Q('.97')
assert beta*Q('.098')*10**7 < Q('.4')
assert beta*410000 < Q('.4') and 410000 < 13000*10**7
assert Q('.97')**2 > 2*Q('.4')**2
print('PASS uniform Gram comparison')
