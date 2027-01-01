"""Approximate intersections in printed coordinates. Each row is k followed by
four alternative halo determinations in panel order, left to right then down."""
if not __debug__: raise SystemExit("run without -O")
import pymupdf as pdf
import numpy as np
f=pdf.open('scratch/2606.16145.pdf')
def lines(i,n):
 ds=[d for d in f[i].get_drawings() if len(d['items'])==n and d['color'] and max(d['color'])<.1 and d['rect'].width>40]
 assert len(ds)==4
 for j,d in enumerate(ds):
    vec=d['items']
    x,y=np.array([list(r[1]) for r in vec]+[list(vec[-1][2])]).T
    yield j,x,y
out=[[1],[1.5],[2]]
for j,x,y in lines(14,3):
 y0=[78.5853,248.406][j//2]
 assert y[-1]<=y0<y[-2]
 out[0].append(10**(7+(np.interp(y0,y[::-1],x[::-1])-x[0])/60.23349))
for j,x,y in lines(17,39):
 k=1+(x-103.780502-232.102*(j%2))/156.65413
 lg=9-((y-149.86917-169.697*(j//2))/27.45388)
 for i in [1,2]:
    assert k[-1]<out[i][0]<k[0]
    out[i].append(10**np.interp(out[i][0],k[::-1],lg[::-1]))
np.savetxt('data/dwarfs.txt',out,fmt='%.5g')
