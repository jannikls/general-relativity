if not __debug__: raise SystemExit("run without -O")
from pathlib import Path
import numpy as np,pymupdf as pdf, json,shutil,hashlib
d=Path('data');s=Path('scratch')
k=next(s.glob('KM3*/data'))
files=['supplementary/simulations/effective_area_brighttrackselection_allflavour_skyavg.json','external/flux_constraints/limits_differential_icecube-ehe.json','external/flux_constraints/limits_differential_auger.json']
for name,file in zip(['KM','IC9lim','AUGlim'],files):
 a=json.loads((k/file).read_text(),parse_float=str,parse_int=str)
 def unpack(y):return list(y.values()) if type(y)==dict else y
 x,y=[unpack(a[i]) for i in a if '[' in i]
 (d/(name+'.txt')).write_text(''.join(i+' '+j+'\n' for i,j in zip(x,y)))
 print(name,hashlib.sha256((k/file).read_bytes()).hexdigest(),file)
def extract(ident,page,n,path,x0,xscale,y0,yscale,ym):
 f=pdf.open(s/(ident+'.pdf'))
 line,=[v for v in f[page-1].get_drawings() if len(v['items'])==n and v['rect'].y0<ym and (n!=98 or v['color']==(0.,0.,0.))]
 points=line['items']
 xy=np.array([list(r[1]) for r in points]+[list(points[-1][2])])
 X=10**(6+(xy[:,0]-x0)/xscale)
 Y=10**((3 if path=='IC12' else 1)+(y0-xy[:,1])/yscale)
 assert np.all(np.diff(X)>0)
 np.savetxt(d/(path+'.txt'),np.c_[X,Y],fmt='%.10g')
 print(path,'cm2',X[0],Y[0],X[-1],Y[-1])
extract('2502.01963',12,98,'IC12',101.7596,40.39045,151.7072,14.89438,160)
for n,name in [(53,'KMfig'),(60,'IC9fig'),(30,'AUG')]:
 extract('2502.08173',11,n,name,362.515,36.918,574.567,16.2361,570)
a=s/'15755689'
x=np.load(a/'k_values.npy')
g=np.load(a/'gamma_constraints_fPBH=1.npy')
v=np.load(a/'neutrino_constraints_fPBH=1.npy')[:,:2]
np.savetxt(d/'chianese.txt',np.c_[x,g,v],fmt=['%.1f']+['%.17g']*11)
a=s/'10718218'
mass=np.load(a/'m_init.npy')
cols=[mass,np.load(a/'k_cmb.npy'),np.load(a/'k_bbn.npy'),*np.load(a/'k_galactic_secondary.npy'),*np.load(a/'k_extragalactic_secondary.npy')]
np.savetxt(d/'thoss.txt',np.array(cols).T,fmt='%.17g')
