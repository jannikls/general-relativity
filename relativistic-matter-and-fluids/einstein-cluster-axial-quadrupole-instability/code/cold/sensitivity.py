import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e1_cold_shoot as E
from flint import acb, arb
z0 = acb(arb('0.000009944254122562306340324993580753879658'), arb('0.003413962220508347532341074243111876279444'))
F = E.Fmatch(z0, 0.1); dz = acb('1e-20'); Fp = (E.Fmatch(z0 + dz, 0.1) - F)/dz
print('control %-10s |F(z0)| = %s   |F/F\'| = %s' % (E.CTRL or 'none', abs(F).str(6), abs(F/Fp).str(6)))
