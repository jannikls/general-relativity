"""Vectorized screening and interval verification of selected singular points."""
if not __debug__: raise RuntimeError("Run without -O")
from kerr_3freq import *
def sep(a,e,x):
    lo=(1+np.sqrt(1-a*a))*(1+e)
    hi=13+0.*x+0.*e
    with np.errstate(all='ignore'):
        for i in range(49):
            p=(hi+lo)/2
            E,L,Q,A,B,C,D,l=constants(a,p,e,x,np.sqrt)
            ok=(E<1)&(B>C)&(l>0)&(C>0.999)
            hi=np.where(ok,p,hi)
            lo=np.where(ok,lo,p)
    return hi

def dif(a,p,e,x):
    y=np.stack(np.broadcast_arrays(p,e,x),-1)
    o,u,*_=orbit(np.asarray(a)[...,None],*np.moveaxis(y[...,None,:]+1e-20j*np.eye(3),-1,0),False)
    return [np.moveaxis(np.imag(v),0,-2)*1e20 for v in (o,u)]
def det(mat):
    return np.sum(np.cross(mat[...,0,:],mat[...,1,:])*mat[...,2,:],-1)


SPINS=[.01,.1,.3,.5,.7,.9,.95,.98,.99,.995,.99671801274,.997,.999,.9995,.9997,.9999,.99999,.999999,.9999999]
ECC=[.005,.02,.04,.055,.06,.08,.1,.12,.15,.25,.4,.6,.8,.95]
INCL=[-.999,-.9,-.6,-.3,-.05,.05,.3,.6,.75,.80,.81,.82,.83,.84,.85,.86,.87,.88,.89,.90,.92,.95,.999]

def screen():
    import csv
    a,e,x=np.meshgrid(SPINS,ECC,INCL,indexing='ij')
    s=sep(a,e,x)
    t=np.geomspace(1.e-5,40,33)
    count=np.zeros_like(s,dtype=int)
    minimum=np.full_like(s,np.inf)
    brackets=[]
    for i,offset in enumerate(t):
        p=s+offset
        j,k=map(det,dif(a,p,e,x))
        assert np.all(np.isfinite(j+k)) and np.all(k>0)
        minimum=np.minimum(minimum,k)
        o,u,g,c,r=orbit(a,p,e,x,False)
        assert np.all((o[2]*x>0)&(r[1]>r[2])&(r[2]>r[3])&(r[1]>1+np.sqrt(1-a*a))&(g>0))
        if i:
            mask=j*prev<0
            count+=mask
            brackets.extend(zip(a[mask],e[mask],x[mask],s[mask]+t[i-1],p[mask],np.sign(prev[mask])))
        prev=j
    assert len(brackets)==count.sum()>0
    with open('survey.csv','w') as f:
        wr=csv.writer(f)
        wr.writerow('a e x estimated_psep sign_changes min_Mino_det_pex'.split())
        wr.writerows(zip(*(v.ravel() for v in (a,e,x,s,count,minimum))))
    print('sampled',a.size*len(t),'changes',len(brackets),'max per ray',count.max(),flush=True)
    a,e,x,l,r,sign=np.array(brackets).T
    for _ in range(18):
        p=(l+r)/2
        j=det(dif(a,p,e,x)[0])
        l,r=np.where(j*sign>0,p,l),np.where(j*sign>0,r,p)
    with open('candidates.csv','w') as f:
        wr=csv.writer(f)
        wr.writerow('a e x p'.split())
        wr.writerows(zip(a,e,x,(l+r)/2))

if __name__=='__main__':screen()
