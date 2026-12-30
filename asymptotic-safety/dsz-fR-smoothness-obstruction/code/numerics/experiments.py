"""Finite offset reconstruction. The solver is allowed to cross events."""
import json,sys,scipy,mpmath as mp,numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import dsz_emulate as M
import dszlib as D
def value(h,p,e):
    y0=D.origin_germ(mp.pi**2*h,mp.pi**2*p,N=30).state(mp.mpf('.01'),2)
    s=solve_ivp(M.rhs,(.01,M.A-e),[float(x) for x in y0],method='DOP853',rtol=3e-12,atol=2e-14)
    if not s.success or M.TS(s.t[-1],s.y[:,-1])[0]>=0: raise ValueError('lost branch')
    return float(D.B_fun(D.A_SING_mp(),*[mp.mpf(v) for v in s.y[:,-1]])/mp.pi**2)
if __name__=='__main__':
    if sys.argv[1]=='scan':
        print('slope,offset,height,residual')
        for p in [-.0364,-.038,-.040,-.0424,-.045,-.0469,-.05,-.0514,-.054,-.0559,-.058,-.060,-.0609]:
            for e,h1,h2 in [(.03,.0284,.04423),(.01,.02938,.04646),(.003,.029943,.0478),(.001,.03023,.048515)]:
                h=h1+(p+.0364)/(-.0236)*(h2-h1)
                f=lambda x:value(x,p,e)
                xs=np.arange(h-.001,h+.0015,.0001)
                last=None
                for x in xs:
                    try:y=f(x)
                    except (ValueError,ArithmeticError,TypeError):last=None; continue
                    if last and y*last[1]<=0:
                        root=brentq(f,last[0],x,xtol=1.e-13)
                        print(f'{p},{e},{root:.13f},{f(root):.3g}',flush=True)
                        break
                    last=(x,y)
    else:
        for h,p in [('.0299','-.0364'),('.02995','-.03635'),('.02985','-.03645'),('.02985','-.03635'),('.02995','-.03645')]:
            for method in ['DOP853','LSODA','Radau']:
                if method=='Radau' and h!='.0299': continue
                for tol in (1e-8,1e-12):
                    for e in ([.001,.00001] if h=='.0299' else [.001]):
                        rec=M.run(h,p,e,1e-6,method,tol)
                        rec.update(scipy=scipy.__version__,rtol=tol)
                        print(json.dumps(rec),flush=True)
