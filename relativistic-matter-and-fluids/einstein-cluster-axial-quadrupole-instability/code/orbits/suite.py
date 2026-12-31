"""One independent integration per case. Four different refinement axes."""
import settings
cases={}
for n in (20,32,48):
    for kind in ('cold','warm','free'):
        cases[kind+str(n)]=dict(N=n,kind=kind,dt=1,static=600,nE=6,density=3,nmax=7)
cases['warm64']=dict(N=64,dt=1,static=800,nE=7,density=3,nmax=9,nangle=128)
cases['phase32']=dict(N=32,dt=1,static=800,nE=9,density=5,nmax=10,nangle=160)
cases['basis32']=dict(N=32,dt=1,static=600,nE=6,density=3,nmax=7,degree=2)
cases['outer32']=dict(N=32,dt=1,static=600,nE=6,density=3,nmax=7,outer=7300)
for k,dt in [('half32',.5),('double32',2)]:
    cases[k]=dict(N=32,dt=dt,static=600,nE=6,density=3,nmax=7)
for n in (64,128,256):
    cases['edge'+str(n)]=dict(N=n,kind='cold',carrier=90,dt=.5,stop=3200)
if __name__=='__main__':
    import sys
    from evolution import run,save
    for name in sys.argv[1:] or cases:save(name,*run(**cases[name]))
