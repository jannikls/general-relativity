# Newton iteration for the complex growing zero from an 8-digit start, own unreduced solver.
import os, sys
os.environ.setdefault('EC_PREC', '800'); os.environ.setdefault('EC_ORDER', '110')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e1_cold_shoot as E
from flint import acb, arb
claim = acb(arb('0.000009944254122562306340324993580753879658'), arb('0.003413962220508347532341074243111876279444'))
z = acb(arb('0.0000099442541'), arb('0.00341396222'))
for it in range(7):
    F = E.Fmatch(z, 0.1)
    dz = acb(arb(10)**(-45))
    Fp = (E.Fmatch(z + dz, 0.1) - F)/dz
    step = -F/Fp
    z = acb(z.real.mid() + step.real.mid(), z.imag.mid() + step.imag.mid())
    print('iter %d |step| = %s' % (it, abs(step).str(5)), flush=True)
print('converged zero  Re =', z.real.str(50, radius=False))
print('                Im =', z.imag.str(50, radius=False))
print('minus claim     :', (z - claim).str(6))
Fz = E.Fmatch(claim, 0.1); Fz2 = E.Fmatch(claim, 0.04)
dz = acb(arb(10)**(-45)); Fp = (E.Fmatch(claim + dz, 0.1) - Fz)/dz
print('F(claim) path A :', Fz.str(8)); print('F(claim) path B :', Fz2.str(8))
print("F'(claim)       :", Fp.str(12), ' Newton correction at claim:', (-Fz/Fp).str(6))
