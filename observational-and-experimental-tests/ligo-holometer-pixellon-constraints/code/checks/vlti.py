"""Read the Fig 1 markers in GRAVITY independently of the caption."""
from pathlib import Path
import pymupdf as pdf
import numpy as np
d=pdf.open('scratch/1910.00593.pdf')
page=d[2]
g=page.get_drawings()
ticks=sorted([y for e in g for x,y,u,v in [e['rect']] if 99<x<100 and 4<u-x<5 and v==y and 385<y<558])
assert len(ticks)==5
print('V^2 ticks .9 through .5',ticks)
m,b=np.polyfit(ticks,np.arange(9,4,-1)/10,1)
for name,left,right in [('all',99,314),('selected',314,530)]:
 # UT3-UT2 is the red series. Exclude the legend by location and require a circular marker.
 pts=[(x+u,y+v) for e in g for x,y,u,v in [e['rect']] if e['color'] and abs(e['color'][0]-214/255)<1.e-5 and len(e['items'])==8 and left<x<right and 380<y<580 and not (y>535 and x>403)]
 ys=np.array([v/2*m+b for u,v in pts])
 print(name,len(ys),ys,'min median max',min(ys),np.median(ys),max(ys))
 assert len(ys)==13
 assert max(ys)<.65 if name=='all' else .78<np.median(ys)<.82
assert 'PDS 456' in page.get_text()
print('Panel b reaches ~0.8, points straddle it. This is a plotting check only.')
