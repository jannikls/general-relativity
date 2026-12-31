"""Read HDF5 chunks from public HTTP byte ranges. Gaps raise IOError, never fill."""
from pathlib import Path
import subprocess, hashlib, json
import io, h5py, re, numpy as np
from scipy import signal
from independent import Experiment, FS, responses, scores
def tasks():
    for event,run in [('GW250114_082203','O4b'),('GW150914','O1')]:
        for rec in json.loads(Path('data/'+event+'.json').read_text())['results']:
            if rec['sample_rate_kHz'] != 16:
                continue
            bucket,name=rec['hdf5_url'].split('/')[-2:]
            layout='O4b_16KHZ_R1/STRAIN_HDF' if run=='O4b' else 'strain.16k/hdf.v1'
            rel=f"/gwdata/{run}/{layout}/{rec['detector']}/{bucket}/{name}"
            yield Path('16')/name,rel,None

class HTTPFile(io.RawIOBase):
    def __init__(self,path,rel):
        self.rel=rel
        self.base=Path('pieces')/path.stem
        self.base.mkdir(exist_ok=True,parents=True)
        self.pos=0
        self.size=0
        self.load(0)
    def load(self,block):
        part=self.base/str(block)
        unit=4*1024**2
        if not part.exists():
            a=block*unit
            for host in ['lond-osdf-xcache01.es.net','amst-osdf-xcache01.es.net','osdf1.amst.nrp.internet2.edu']:
                url='https://'+host+':8443'+self.rel
                t=part.with_suffix('.tmp')
                result=subprocess.run(['curl','-sS','--max-time','20','-D','-','-r',f'{a}-{a+unit-1}','-o',str(t),url],stdout=subprocess.PIPE,text=True)
                m=re.search(r'content-range: bytes (\d+)-(\d+)/(\d+)',result.stdout,re.I)
                print(url,'block',block,'curl',result.returncode,'bytes',t.stat().st_size if t.exists() else 0)
                if result.returncode==0 and m:
                    start,end,total=map(int,m.groups())
                    if start==a and end==min(a+unit,total)-1 and t.stat().st_size==end-start+1:
                        print('range',m.group(0),'sha256',hashlib.sha256(t.read_bytes()).hexdigest())
                        t.rename(part)
                        (self.base/'length').write_text(str(total))
                        break
            else: raise IOError('no range '+str(block))
        self.size=int((self.base/'length').read_text())
        return part
    def tell(self): return self.pos
    def seek(self,offset,whence=0):
        self.pos=[0,self.pos,self.size][whence]+offset
        return self.pos
    def readinto(self,b):
        n=0
        while n<len(b) and self.pos<self.size:
            k,offset=divmod(self.pos,4*1024**2)
            with self.load(k).open('rb') as f:
                f.seek(offset)
                data=f.read(len(b)-n)
                if not data: raise IOError('unexpected end')
                b[n:n+len(data)]=data
                self.pos+=len(data)
                n+=len(data)
        return n
def verify(i):
    z=Experiment(i)
    templates,kernels,smin=responses(z)
    windows=[]
    for d,letter in enumerate('HL'):
        path,rel,pin=next(t for t in tasks() if t[0].parent.name=='16' and t[0].name.startswith(letter+'-') and ('O4b' in t[1])==(i==0))
        data=path if path.exists() else HTTPFile(path,rel)
        with h5py.File(data,'r') as h:
            s=h['strain/Strain']
            print(path,s.shape,s.chunks,dict(s.attrs))
            assert s.attrs['Xspacing']==1/16384 and s.attrs['Xstart']==[1420877824,1126256640][i]
            t=[317,2822][i]
            raw=s[(t-6)*16384:(t+7)*16384]
        assert np.isfinite(raw).all()
        center=6*FS+z.loc[-1,d]%FS
        for method in ['decimate','kaiser']:
            y=(signal.decimate(raw,4,zero_phase=True) if method=='decimate' else
               signal.resample_poly(raw,1,4,window=('kaiser',12.)))*1e21
            overlap=z.x[d][(t-6)*FS:(t+7)*FS]
            f=signal.butter(6,[40,550],fs=FS,btype='bandpass',output='sos')
            a,b=signal.sosfiltfilt(f,np.stack([y,overlap]))[:,2*FS:-2*FS]
            print(z.name,letter,method,'9 s 40-550 Hz: corr, relative RMS error, gain',np.corrcoef(a,b)[0,1],np.linalg.norm(a-b)/np.linalg.norm(b),a@b/(b@b))
            if method=='decimate': windows.append(y[center:center+FS])
    prediction=scores(np.stack(windows)[None],kernels)[0]
    print(z.name,'16k decimated event with 4k reference filters',prediction,'original',scores(np.stack([z.cut(d,0,FS)[-1] for d in range(2)])[None],kernels)[0])
if __name__=='__main__':
    for i in [0,1]:
        verify(i)
