"""Independent harmonic-gauge polynomial solver, compared to conformal jets."""
from guard import archive, files
files('forces.json')
import json
from fractions import Fraction
from integrate import np, solve_ivp, calc, ic, kas, zero
def compile_table():
    data=json.load(open('forces.json'))
    rows=[]
    for op in ('J','X2','Y2'):
        for target in ('energy','s1','s2','s3'):
            rows.append({tuple(map(int,key.split(',')))+tuple(row[:3]):float(Fraction(row[3]))
              for key,L in data[op][target].items() for row in L})
    keys=sorted(set().union(*rows))
    return np.array(keys).T,np.array([[row.get(key,0.) for key in keys] for row in rows])
exps,coeffs=compile_table()
def poly(x,v):
    powers=np.ones((6,9))
    powers[:,1:]=np.r_[x,v][:,None]
    powers=np.cumprod(powers,axis=1)
    return (coeffs@np.prod(powers[np.arange(6)[:,None],exps],axis=0)).reshape(3,4)
def transform(y):
    return np.r_[y[0]+y[1:4],np.exp(2*y[0])*(y[4]+y[5:8])]
def run():
    files('gr.csv', 'orJ.csv', 'orQ.csv', 'orX2.csv', 'orY2.csv')
    n=np.full(3,.06)
    z=kas(2)-1/3
    gr=np.loadtxt('gr.csv',delimiter=',')
    top=0.
    for row in gr[::5]:
        y=row[1:9]
        a=np.exp(y[0])
        t=transform(y)
        p=poly(n*np.exp(2*t[:3]),t[3:])
        gr0=calc(y,n,zero)
        for i,k in enumerate((4,6,6)):
            c=np.eye(3)[i]*a**(3*k)
            f=calc(y,n,c)
            # q'' = -r + a^4 (delta A' + delta z' + corrected constraint/6)
            # c cancels V^-k. The solver already multiplied derivatives by a².
            de=a**4*(f[14]-gr0[14])
            direct=np.r_[de,a**2*(f[4]-gr0[4]+f[5:8]-gr0[5:8])+de/6]
            top=max(top,np.max(abs(p[i]-direct)/(1+abs(p[i]))))
    print('41 GR-shell states x 3 operators x 4 outputs, max |diff|/(1+|poly|)',top)
    if not (top<1.e-10): raise AssertionError('compare.py check 42')
    for name,c in [('J',np.array([1.e-14,0.,0.])),('X2',np.array([0.,1.e-21,0.])),
            ('Y2',np.array([0.,0.,1.e-21])),('Q',np.array([0.,1.e-21,1.e-21]))]:
        y=transform(ic(n,c,zero,z,0))
        def rhs(s,y):
            q,v=y[:3],y[3:]
            x=n*np.exp(2*q)
            r=(x*x-(np.roll(x,1)-np.roll(x,-1))**2)/2
            C=c*np.exp(-np.sum(q)*np.array([4,6,6]))
            return np.r_[v,-r+C@poly(x,v)[:,1:]]
        sol=solve_ivp(rhs,(0,gr[-1,0]),y,method='DOP853',rtol=3e-13,atol=5e-15,t_eval=gr[:,0],max_step=.06)
        if not (sol.success): raise AssertionError('compare.py check 53')
        P=sol.y[3:,:].T
        P=P/P.sum(axis=1)[:,None]
        jets=np.loadtxt('or'+name+'.csv',delimiter=',')[:,9:12]
        shift=np.max(abs(jets-gr[:,9:12]))
        print(name,'peak shift',shift,'max gauge implementation gap',np.max(abs(jets-P)))
        if not (np.max(abs(jets-P)) < .002*shift+1e-12): raise AssertionError('compare.py check 59')
    print('PASS')
if __name__=='__main__': run()
