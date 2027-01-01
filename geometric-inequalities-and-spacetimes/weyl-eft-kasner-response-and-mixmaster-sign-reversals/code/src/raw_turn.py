"""Short fourth-order integrations straddling a directional turning event."""
from guard import archive, files
from integrate import np, solve_ivp, calc, ic, zero
def run():
    n=np.array([4.,.01,.01])/7
    v=np.array([0.,1.,3.96])/7
    z=v-np.mean(v)
    target=np.array([2223478308876/244140625/7**6,
        622628534025436176/152587890625/7**8,1956623914071895104/152587890625/7**8])
    lines=[]
    for op,coeff in [('J',np.array([.00035,0.,0.])),('Q',np.array([0.,.00005,.000035])),('M',np.array([.0002,.00004,.00003]))]:
        for lam in (1.,.5,.25):
            c=lam*coeff
            y=ic(n,c,zero,z,1)
            def rhs(s,b): return calc(b,n,c,1)[:14]
            def event(s,b): return b[4]+b[5]
            def evolve(step):
                a=[]
                for end in (-.04,.04):
                    sol=solve_ivp(rhs,(0,end),y,method='DOP853',rtol=3e-13,atol=2e-15,
                        max_step=step,t_eval=np.linspace(0,end,81),events=event)
                    if not (sol.success): raise AssertionError('raw_turn.py check 21')
                    a.append(sol)
                roots=np.concatenate([i.t_events[0] for i in a])
                if not (len(roots)==1): raise AssertionError('raw_turn.py check 24')
                return roots[0],np.vstack([a[0].y.T[::-1],a[1].y.T[1:]])
            t,Y=evolve(.0005)
            t2,Y2=evolve(.00025)
            P=1/3+Y[:,5]/(3*Y[:,4])
            f=np.array([calc(i,n,c,1) for i in Y])
            res=np.max(abs(f[:,14])/(6*Y[:,4]**2+np.sum(Y[:,5:8]**2,axis=1)))
            en=f[:,14]-np.array([calc(i,n,zero)[14] for i in Y])
            det=np.min(abs(f[:,15]))
            pred=c@target
            print(op,lam,'s_turn',t,'P1_past_future',P[0],P[-1],'en0/pred',en[80]/pred,'res',res,'min_det',det,'dt_refine',abs(t2-t))
            if not (P[0]>0>P[-1] and np.all(Y[:,4]>0)): raise AssertionError('raw_turn.py check 35')
            if not (res<1e-10 and abs(t2-t)<1.e-10 and np.max(abs(Y2-Y))<1e-8): raise AssertionError('raw_turn.py check 36')
            if not (np.all(f[:,15]*f[0,15]>0) and en[80]>0): raise AssertionError('raw_turn.py check 37')
            if not (abs(en[80]/pred-1)<.1): raise AssertionError('raw_turn.py check 38')
            if lam==1:
                lines.append(np.column_stack((P,en,f[:,14],f[:,15])))
    np.savetxt('events.csv',np.column_stack([np.linspace(-.04,.04,161)]+lines),delimiter=',',
        header='s,'+','.join(op+'_'+x for op in ('J','Q','M') for x in ('P1','en','constraint','det')))
    files('events.csv')
    print('PASS')
if __name__=='__main__': run()
