"""Outer arithmetic of bounds.md. No PDE or fixed-point proof is automated."""
from fractions import Fraction as Q


def check(value, ceiling, label):
    if value > ceiling:
        raise ArithmeticError(f"{label} exceeds allowance: {value} > {ceiling}")
    return ceiling


# Inputs from the geometric and matter bounds in sections 2 and 3.
spatial_to_phase = 4
phase_to_spatial = 4
angular_div = 1000
pi16 = 51
U, dU, dgU = 8, 10**10, 10**6
M = check(pi16*2*U*4*phase_to_spatial, 10**5, "moment")
eq = check(3+4*M, 10**6, "norm equivalence")
phase = check(6*10**12+2*6*16*10**10*spatial_to_phase, 10**15, "particle")
regular = check(4*(6*dU*phase_to_spatial+10*dgU+
                   angular_div*3*U*phase_to_spatial), 10**15, "regular stress")
moment_rate = check(4*pi16*phase_to_spatial*(
    6*10**16+2*U*(phase+1000)+angular_div*3*5*2*U), 10**22, "moment time row")
geometry = 10**22
# l2 weighted W costs at most 2 per Cartesian derivative.
field = 1+M+pi16*regular+2*geometry+10**3*M+moment_rate
gradient = 2*3*((angular_div+20)*M+moment_rate)
C0 = check((field+gradient+phase)*eq, 10**31, "bounded operator")
forcing = check(eq**2+eq*(1+7*M), 10**20, "forced estimate")
correction = 10**400
residual = 10**300+10**250
norm_inverse = 10**6
packet = check(norm_inverse*(correction+forcing*(correction+residual)), 10**450,
               "packet before absorbing 1+t")
CE = check(C0+1, 10**32, "Gronwall exponent")
CP = check(packet, 10**600, "packet coefficient")
c1 = Q(1,8*CE)
log_width = 10**36
power = Q(1,4)-c1*CE
if power != Q(1,8) or c1*log_width < 600:
    raise ArithmeticError("time interval too short")
# log(10)<3 by 1+3+9/2+27/6>10. At worst, relative output
# error is 10^(600+70+470)*exp(-power*log_width).
if CP*10**70*10**470 != 10**1140 or 3*(1140+1) >= power*log_width:
    raise ArithmeticError("insufficient smallness")
print("Gronwall 10^32, packet 10^600, time coefficient 1/(8*10^32)")
print("minimum end time", c1*log_width, "remaining power", power)
for t, rate in ((300, Q("0.0035")), (600, Q("0.0017"))):
    x = rate*t
    lower = Q("0.9")*(1+x+x*x/2)
    if lower <= 2:
        raise ArithmeticError("doubling failed")
    print("time", t, "growth lower bound", lower)
