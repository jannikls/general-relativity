"""Fresh O4 spectral reductions. Run separately from the interval checks."""
import numpy as np, h5py, os, hashlib
from pathlib import Path
from scipy.signal import periodogram
from scipy.stats import chi2
T=Path(os.environ.get('T','.'))
N=16384
win=np.hanning(N+1)[:-1]
grid=np.arange(500,4901,50)
for file in sorted((T/'data/strain').glob('*.hdf5')):
 tag=file.stem
 with h5py.File(file,'r') as d:
  gps=int(d['meta/GPSstart'][()])
  assert gps==dict(a=1376088064,b=1420877824)[tag[-1]] and d['meta/Detector'][()].decode()==tag[0]+'1'
  assert d['quality/simple/DQShortnames'][0]==b'DATA'
  good=d['quality/simple/DQmask'][:]%2==1
  h=d['strain/Strain']
  assert h.shape==(4096*N,) and h.attrs['Xspacing']==1/N
  x=h[:]
 print(tag,gps,'raw strain SHA256',hashlib.sha256(x.tobytes()).hexdigest())
 starts=np.arange(8191)
 starts=starts[good[starts//2]]
 ids=[];parts=[]
 for i in range(0,len(starts),80):
  j=starts[i:i+80]
  a=x[(j[:,None]*8192)+np.arange(N)]
  sel=np.isfinite(a).all(axis=1)
  if sel.any():
   freq,p=periodogram(a[sel],N,window=win,scaling='density',detrend='constant')
   parts.append(p[:,:7001].copy()); ids.extend(j[sel])
 del x
 ids=np.array(ids)
 p=np.vstack(parts);del parts
 n=sum(ids%2==0)
 assert n==good.sum()
 print('DQ, nonoverlap, half-overlap, cross-DQ starts',good.sum(),n,len(ids),sum(~good[(ids+1)//2]))
 m=np.median(p,axis=0)/np.log(2)
 avg=np.mean(p[ids%2==0],axis=0);del p
 ref=np.loadtxt(T/'data'/('psd_'+tag+'.txt'))
 assert np.array_equal(ref[:,0],freq[:7001])
 rec=np.array([m,avg]).T
 dev=np.abs(rec[1:]/ref[1:,1:]-1)
 print('max relative PSD delta f>=1',dev.max(),'DC',rec[0],ref[0,1:])
 assert np.allclose(rec,ref[:,1:],rtol=2e-10,atol=0)
 med=np.median(m[grid[:,None]+np.arange(-31,32)],axis=1)
 table=np.column_stack((grid,med,avg[grid],np.full(89,n)))
 assert np.allclose(table,np.loadtxt(T/'data'/('grid_'+tag+'.txt')),rtol=2e-10,atol=0)
 print('ASD e-23',np.sqrt(np.median(m[np.array([1000,2000,3000])[:,None]+np.arange(-40,40)],axis=1))*1e23)
 print('89-test inflation',2*n/chi2.ppf(.05/89,2*n))
 np.savetxt('evidence/'+tag+'.txt',table,fmt=['%d','%.16e','%.16e','%d'])
