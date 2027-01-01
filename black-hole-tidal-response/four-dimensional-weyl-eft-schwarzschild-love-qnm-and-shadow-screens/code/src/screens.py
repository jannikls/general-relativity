"""Arithmetic of specified tolerance projections. No posterior or significance calculation."""
from flint import arb as A,ctx
from verified import checked
K=checked('kerr.json')
kerr={'0.67':('0.5198557551704818','-0.08184520591058912'),
      '0.68':('0.5239751042900842','-0.08151262363119813'),
      '0.69':('0.5282207863216012','-0.08116228777249605')}
models=['cubic_even','quartic_1','quartic_2']
def run():
    # Nominal solar GM in m^3 s^-2 and exact SI speed of light.
    unit=A(13271244*10**13)/299792458**2/1000
    assert A('1.476') < unit < A('1.477')
    mass=A('62.7')*unit
    print('M_source km',mass)
    for name,lo,hi in [('GW250114',('0','-0.10'),('0.04','0.09')),
                       ('GWTC4_hier',('-0.06','0'),('0.06','0.34')),
                       ('GWTC4_joint',('-0.02','0.06'),('0.03','0.28'))]:
        print(name,'published rounded marginal endpoints',lo,hi)
    F,T=A('0.04'),A('0.10')
    for s,(wr,wi) in kerr.items():
        for side in ['plus','minus']:
            cols=[]
            for j,model in enumerate(models):
                dr,di,er,ei=map(A,K[model+'_'+side+'_2']['rows'][s])
                a,b=dr/A(wr),-di/A(wi)
                cols.append((a,b))
                v=min(F/abs(a),T/abs(b))
                p=4 if j==0 else 6
                print('single',s,side,model,'df',a,'dtau',b,'max dimensionless',v,'Lambda_km^-1',1/(mass*v.root(p)))
            # Eliminate signed x using -d*f+a*tau. Other couplings nonnegative.
            (a,d),(b,e),(c,g)=cols
            t=a*e-d*b
            u=a*g-d*c
            assert t*u>0
            limit=abs(d)*F+abs(a)*T
            Y,Z=limit/abs(t),limit/abs(u)
            # Sharp absolute x from the two 2x2 subproblems and pure x segment.
            candidates=[min(F/abs(a),T/abs(d))]
            for p,q,det in [(b,e,t),(c,g,u)]:
                for f in [F,-F]:
                    for h in [T,-T]:
                        ray=(a*h-d*f)/det
                        assert 0 not in ray
                        if ray>0:candidates.append(abs((q*f-p*h)/det))
            X=max(candidates)
            print('cone',s,side,'limits xabs y z',X,Y,Z,'Lambda_km^-1',1/(mass*X.root(4)),1/(mass*Y.root(6)),1/(mass*Z.root(6)))
    for title,tol,M in [('M87_stars','0.18',None),('SgrA_VLTI','0.17',4297000),('SgrA_Keck','0.14',3951000)]:
        for j,c in [(4,A(20)/729),(6,A(832)/19683)]:
            max_c=A(tol)/c
            lam=1/max_c.root(j)
            print(title,'p',j,'coupling max',max_c,'M Lambda',lam,'km^-1',lam/(unit*M) if M else 'mass-scaled only')
    for L in ['34.3','35.0','38.7']:
        print('GWTC-3 published length endpoint km',L,'reciprocal km^-1',1/A(L))
for bits in [256,512]:
    ctx.prec=bits;ctx.threads=1
    print('bits',bits)
    run()

