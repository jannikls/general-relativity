"""Numerical mode and control suite. A sign search on a finite mesh can miss roots."""
import settings, warm, numpy as np, copy, sys
from scipy.optimize import brentq
from scipy.linalg import eigvalsh
def modes(rs,grid,depth=7,**kw):
    def eig(l):return eigvalsh(rs.pencil(l,**kw))[-depth:][::-1]
    ev=np.array([eig(l) for l in grid])
    assert np.isfinite(ev).all() and (ev[:,-1]<0).all()
    print('positive inertia',np.sum(ev>0,axis=1).tolist(),flush=True)
    roots=[]
    for i,k in zip(*np.nonzero(ev[1:]*ev[:-1]<0)):
        roots.append(brentq(lambda z:eig(z)[k],grid[i],grid[i+1],xtol=1.e-13))
    print('roots',*['%.11f'%v for v in sorted(roots,reverse=True)],flush=True)
    return sorted(roots,reverse=True)
def basis(st,n,d,e,j,k):
    rs=warm.Response(st,nb=n,dR=d,ns=e,J=j,nxi=k)
    print('grid',st.sigma,n,d,e,j,k,rs.norb,'domain',rs.r1,rs.r2,flush=True)
    return rs
def static(w,h,**kw):
    s=warm.Star(w,h=h,**kw)
    assert s.resid<2e-12
    print('static',w,h,s.M,s.resid,s.matter_lo,s.matter_hi,max(2*s.m/s.r),flush=True)
    return s
if __name__=='__main__':
    case=sys.argv[1]
    if case=='refine':
        for h,grids in [(.0025,[(70,.02,6,5,64),(140,.01,6,5,64),(140,.01,6,8,96)]),(.00125,[(140,.01,6,5,64),(200,.005,8,7,96)])]:
            st=static(.01,h)
            for spec in grids:
                rs=basis(st,*spec)
                roots=modes(rs,np.linspace(.0002,.0045,44))
                assert len(roots)==5 and abs(roots[0]-.0028922)<4e-7
                # Sensitivity to an incorrect power of radius in the inner impedance
                old=rs.robin
                rs.robin=lambda z:(old(z)[0]/rs.r1**2,old(z)[1])
                wrong=brentq(lambda l:eigvalsh(rs.pencil(l))[-1],.0027,.0031,xtol=1e-13)
                print('inner control',wrong,'change',roots[0]-wrong,flush=True)
                del rs
    elif case=='controls':
        rs=basis(static(.01,.00125),140,.01,6,5,64)
        for g in [1,.5,.2,0]:
            print('coupling',g)
            modes(rs,np.linspace(.00005,.006,60),coupling=g)
        grid=np.array([.0003,.001,.002,.0027,.003,.0034,.004,.006,.01,.02])
        for option in [dict(fL_scale=0),dict(qx_scale=0)]:
            print(option)
            modes(rs,grid,**option)
        mask=np.tile(np.arange(-rs.J,rs.J+1),rs.norb)==-1
        for key in ['G','H','nu','WE','WL']:setattr(rs,key,getattr(rs,key)[mask])
        print('single harmonic')
        modes(rs,grid)
    elif case=='widths':
        st=static(.03,.0025,r_lo=.3,r_hi=6.6,band=1.6)
        for spec in [(100,.02,6,7,96),(140,.01,8,10,128)]:
            modes(basis(st,*spec),np.linspace(.0002,.0034,33))
        st=static(.003,.000625,r_lo=.75,r_hi=5.3,band=.25)
        for spec in [(260,.006,5,3,48),(360,.004,5,3,48)]:
            modes(basis(st,*spec),np.linspace(.0028,.0037,19),depth=12)
    else: raise ValueError(case)
