"""Single-wall density divided by positive scale factors, checked in the conformal solver."""
from guard import archive, files
from integrate import np, solve_ivp, calc, ic, zero
from compare import poly,transform
from scipy.optimize import brentq
def polynomial(t):
    return 1280*t**5-3424*t**4+2560*t**3+528*t*t-1420*t+465
def run():
    # Dimensionless rescaling v,x -> (v,x)/7 relative to the integer normalization.
    # This simply divides the quartic energy polynomial by 7^8.
    states=[]
    for eps in (0.,.01):
        v=np.array([0.,1.,4.-4*eps])/7
        n=np.array([4.,eps,eps])/7
        y=ic(n,zero,zero,v-np.mean(v),0)[:8]
        if not (abs(y[4]-np.mean(v))<1e-14): raise AssertionError('turn.py check 15')
        sols=[solve_ivp(lambda s,b:calc(b,n,zero)[:8],(0,end),y,dense_output=True,
             method='DOP853',rtol=2e-13,atol=2e-15,max_step=.015) for end in (-3.1,3.1)]
        if not (all(sol.success for sol in sols)): raise AssertionError('turn.py check 18')
        def value(t):
            s=-7*np.arctanh(t)/4
            row=sols[int(s>0)].sol(s)
            a=np.exp(row[0])
            c=np.array([0.,1.,1.])*a**18
            h=a**4*(calc(row,n,c)[14]-calc(row,n,zero)[14])
            return h*7**8/36864
        ts=np.linspace(-.94,.94,377)
        vals=np.array([value(t) for t in ts])
        if eps==0:
            err=max(abs(vals-polynomial(ts)))
            print('BII max absolute error after normalization',err)
            if not (err<1e-8): raise AssertionError('turn.py check 31')
        else:
            if not (abs(vals[188]-(622628534025436176+1956623914071895104)/152587890625/36864)<1e-10): raise AssertionError('turn.py check 33')
        roots=[brentq(value,t,u) for t,u,a,b in zip(ts,ts[1:],vals,vals[1:]) if a*b<0]
        print('eps',eps,'edge/center/edge',vals[0],vals[188],vals[-1],'bracketed roots',roots)
        if not (len(roots)==2 and vals[0]<0 and vals[188]>0 and vals[-1]<0): raise AssertionError('turn.py check 36')
        states.append(vals)
    np.savetxt('turn.csv',np.column_stack([ts]+states),delimiter=',',header='tau,BII,IX')
    files('turn.csv')
    print('PASS')
if __name__=='__main__': run()
