import numpy as np,h5py,sys
from contextlib import nullcontext
from retrieve import verify
from scipy.signal import windows
from scipy.fft import rfft
for tag in sys.argv[1:]:
 mirror=tag=='mirror'
 if not mirror:assert verify(tag)
 with (nullcontext(None) if mirror else h5py.File('data/strain/'+tag+'.hdf5','r')) as d:
  if mirror:
   h=np.load('.tmp/mirror_Strain.npy',mmap_mode='r')
   n=16384;gps=1376088064
   ok=np.load('.tmp/mirror_DQmask.npy')&1!=0
  else:
   h=d['strain/Strain']; gps=d['meta/GPSstart'][()]; n=round(1/h.attrs['Xspacing'])
   assert n==16384 and len(h)==4096*n
   ok=(d['quality/simple/DQmask'][:]&1)!=0
  win=windows.hann(n,sym=False)
  ps=[]
  for j in range(0,4096,64):
   x=h[j*n:min(4096,j+65)*n].astype(float)*1.e21
   segments=np.lib.stride_tricks.sliding_window_view(x,n)[::n//2][:128]
   starts=2*j+np.arange(len(segments))
   good=np.isfinite(segments).all(1)&ok[starts//2]
   segments=segments[good]
   if len(segments):
    P=np.abs(rfft((segments-segments.mean(axis=1,keepdims=True))*win))**2 * (2/(n*np.sum(win**2)))
    P[:,[0,-1]]/=2
    ps.append((starts[good],P[:,:7001]))
  seg,P=map(np.concatenate,zip(*ps))
 I=seg%2==0
 print(tag,gps,n,ok.sum(),'half-overlap',len(seg),'nonoverlap',I.sum(),flush=True)
 f=np.arange(7001)
 m=P[I].mean(axis=0)*1e-42
 med=np.median(P,axis=0)*1e-42/np.log(2)
 np.savetxt('data/psd_'+tag+'.txt',np.c_[f,med,m],fmt=['%d','%.16e','%.16e'],header=f'{tag} gps={gps} overlapping={len(seg)} independent_model_N={I.sum()} Hz median_corrected mean_nonoverlap')
 g=np.arange(500,4901,50)
 np.savetxt('data/grid_'+tag+'.txt',np.c_[g,[np.median(med[k-31:k+32]) for k in g],m[g],np.full(len(g),I.sum())],fmt=['%d','%.16e','%.16e','%d'],header='Hz running_median mean_nonoverlap N')
 print('ASD',*[np.sqrt(np.median(med[k-40:k+40])) for k in (1000,2000,3000,4000,4900)])
