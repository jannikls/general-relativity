"""Conventional GR dark-siren H0 control. No friction likelihood in this product."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import json
import numpy as np
from catalog import write, cdf

data=json.load(open('data/c3_O3_gwcosmo_H0_event_posteriors.json'))
x=np.array(data.pop('H0_grid'))
assert x.shape==(100,) and np.all(np.diff(x)>0)
rows=[]
for tag,d in data.items():
    assert 'GW170817' not in d and len(d)==46
    p=np.asarray(list(d.values()))
    assert p.shape==(46,100) and (p>0).all()
    log=np.sum(np.log(p),axis=0)
    y=np.exp(log-log.max())
    rows.append([tag,x[y.argmax()],*np.interp([.05,.16,.5,.84,.95],cdf(x,y),x)])
write('H0_control','config mode_grid q05 q16 median q84 q95',rows)
print('GWTC-3 control',len(rows),'configurations x 46 events x 100 points')
early=np.genfromtxt('data/ExtendedDataFigure2.csv',delimiter=',',names=True)
assert len(early)==131072
q=[]
for col in early.dtype.names:
    vals=early[col]
    assert np.isfinite(vals).all() and (vals>0).all()
    q.append([col,*np.quantile(vals,[.05,.1585,.50,.8415,.95])])
write('bright2017','column q05 q1585 q50 q8415 q95',q)
print('GW170817 2017 Extended Data Fig. 2',len(early),'samples per column')
