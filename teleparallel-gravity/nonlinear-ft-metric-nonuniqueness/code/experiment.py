"""Numerical tests of the four-dimensional density and symbolic reductions."""
import events as ev, polynomial as poly, active
poly.extra(poly.torsion());poly.quotient();poly.horizon();poly.flux();poly.static_series()
print('Action arithmetic',ev.mp.dps,'decimal digits. Absolute tolerance',ev.fmt(ev.tol))
ev.decay();ev.branches();ev.exceptional();ev.frozen()
active.seam();active.turns();active.both()
print('Raw EL cases',len(ev.good),'entries',16*len(ev.good),'max |EL|',ev.fmt(max(ev.good)))
print('Negative EL cases',len(ev.badrows),'smallest max |EL|',ev.fmt(min(ev.badrows)))
assert len(ev.good)==102 and len(ev.badrows)==61
assert max(ev.good)<ev.m('3.03e-128') and min(ev.badrows)>ev.m('4.58e-23')
