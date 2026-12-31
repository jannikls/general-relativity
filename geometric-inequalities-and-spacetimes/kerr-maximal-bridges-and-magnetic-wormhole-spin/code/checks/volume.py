"""Enclose each true rate given the exact residual checks in kerr/verify_all.py."""
import csv
from decimal import Decimal
from flint import ctx, arb, acb, acb_poly

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 200
ctx.threads = 1

def enclosure(row):
    d = 1-arb(row["a"])**2
    t = acb_poly([0,1])
    u,z = acb_poly([1]),t
    w = u*arb(row['w_0'])
    for j in range(1,41):
        w += z*arb(row['w_'+str(j)])
        u,z = z,2*t*z-u
    C = 1-d*(w*w+4*(1-t*t)*w.derivative()**2)
    S = (1+d*w)**2+(1-d)/2*(1+t)
    poly = S*C
    def integrand(x,analytic):
        return poly(2*x*x-1).sqrt(analytic=analytic)
    val = acb.integral(integrand,0,1,rel_tol=1e-43,abs_tol=1e-43)
    assert val.imag.contains(0)
    trial = 4*arb.pi()*d.sqrt()*val.real
    assert trial.rad() < arb('1e-39')
    gap = 64*arb.pi()*d*d.sqrt()*arb('1e-60')
    return trial+arb(0,gap)

with open("kerr/kerr_bridge_table.csv") as f:
    rows = list(csv.DictReader(f))
assert len(rows)==108
for row in rows:
    exact = enclosure(row)
    value = row['Vdot']
    unit = arb(10)**(Decimal(value).adjusted()-31)
    error = abs(exact-arb(value))
    print(row['a'],exact.str(41),(error/unit).str(6),flush=True)
    assert error < unit/2
print("PASS all 108 rates at 32 significant figures")
