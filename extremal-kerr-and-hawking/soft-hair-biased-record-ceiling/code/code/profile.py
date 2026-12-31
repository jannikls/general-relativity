"""Diagnostic samples for the same-cell figure. Use the primary quadrature nodes."""
import runpy,sys
sys.argv=['certify.py','256']
p=runpy.run_path('certify.py')
R=p['R']
poly=p['arb_poly']([u-2*v+w for u,v,w in zip(*p['mom'])])
for i in range(129):
    r=R(i)/128*R(2).sqrt()
    K=2*sum(e*p['plus'](1-p['a']*r/t)**2 for e,t in p['comps'])
    W=poly(r*r)
    print('sample',*(format(float(t),'.9f') for t in (r,K,W,K-W)))
