if not __debug__: raise SystemExit("Disable optimized Python before verification")
# z4.py kind n : free ONE coefficient (1/s^2 or 1/s) on top of the fixed resummed law and compare the fitted value with the exact one
import sys; from z2f import *; from an import a6
nu,A,S,L,w,N0,n1s=setup(kind,n); o=np.argsort(S); sel=np.array([i for i in o if S[i]<45]); lab=[tuple(int(z) for z in v) for v in L['lab']]
best=dict(s=[(2,2,0),(2,2,4),(1,2,1)],d=[(2,2,2),(2,2,4),(1,2,4)],p=[(0,3,0),(0,3,1),(0,3,2)])[kind]
for b in best:
    m=L['mem'][lab.index(b)]
    for pw,cx,nm in ((2,c8,'a8'),(1,c6,'a6')):
        for n1 in n1s:
            r=[]
            for sa in (9.,7.) if n1==n1s[0] else (9.,):
                tab=lambda x:np.array([0. if v<sa else m[np.argmin(abs(L['s']-v))]-cx/v**pw for v in x]); gls2.LAW=lambda x,law:tab(x)
                t,sd,ev,hy,rms,tc=fit(nu,A,S,sel,w['cl'],n1,N0,10,sa,1,w['n'],w['sg'],w.get('c0',0.),w.get('cst',0.),ex=True,law=[],p0=pw); u=4.**pw/1e3
                r.append('sa%g: fitted %+.4e(%.1e) exact %+.4e kappa %+.5f ev %.1f'%(sa,t['b0']*u,sd['b0']*u,cx,t[0.],ev))
            print(kind,b,nm,'n1',n1,' | '.join(r),flush=True)
