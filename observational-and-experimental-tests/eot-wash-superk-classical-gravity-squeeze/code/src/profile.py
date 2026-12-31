from model import *
from scipy.optimize import brentq
import csv
from pathlib import Path
out=Path('results')
bal=Balance()
def root(cost,threshold,right=47):
    return brentq(lambda r:cost(r)-threshold,15,right,xtol=1.e-6)
def line(f,x): print(*[format(q,'.17g') for q in x],file=f)
def record(f,name,r,C):
    cost,p,res=fit(C)
    # A few undamped Gauss-Newton iterations, for the interval stationary-point test.
    for _ in range(5):
        mu,s=predict(C,p)
        J=[]
        for v in np.eye(7):
            u,w=predict(C,p+1e-20j*v)
            J.append(np.r_[((u-obs)/w).imag/1e-20,v])
        p=p-np.linalg.lstsq(np.array(J).T,np.r_[(mu-obs)/s,p],rcond=None)[0]
    print(name,r,file=f);line(f,p);line(f,[cost])
    np.savetxt(f,C.reshape(285,-1),fmt='%.17g')
    return cost
c0,p0,res=fit(bal.base)
print('Newton',c0,'data',np.sum(res.fun[:285]**2),'p',p0,flush=True)
np.savetxt(out/'newton.csv',np.c_[S,obs,err,*predict(bal.base,p0),res.fun[:285]],delimiter=',',header='s_um,observed,error,predicted,sigma_eff,model_minus_data_pull',comments='')
truth=predict(bal.base,p0)[0]
rg=[0,5,10,14,17,20,22,24,26,28,30,31,32,33,34,35,36,37,38,39,40,41,42,44,46,48,50,55,60,70]
endpoints={}
with open(out/'profiles.csv','w') as f,open(out/'toys.in','w') as toys:
    rows=csv.writer(f,lineterminator='\n');rows.writerow('kernel R_um chi2 delta0 z e g o1 o2 o3 o4'.split())
    print(sum(r<=42 for r in rg),file=toys)
    for name in 'GEYK':
        def cost(r):return fit(bal.coeff(name,r))[0]
        vals=[]
        for r in rg:
            C=bal.coeff(name,r); costr,p,_=fit(C); vals.append(costr)
            if name!='K' and r<=42:record(toys,name,r,C)
            rows.writerow([name,r,costr,costr-c0,*p])
        print(name,'min index',np.argmin(vals),'delta min',min(vals)-c0,flush=True)
        assert abs(min(vals)-c0)<1e-6
        roots=[root(lambda r:cost(r)-c0,t) for t in (2.705543454,2.71,3.84,3.841458821,6.17)]
        print(name,'crossings',roots,flush=True)
        endpoints[name]=roots
        if name!='K':
            target=lambda r:fit(bal.coeff(name,r),y=truth,aux=p0)[0]
            print(name,'Asimov 3.84',root(target,3.84,55),flush=True)
with open(out/'stations.in','w') as f:
    record(f,'N',0,bal.base)
    for name in 'GEY':
        for i in [0,2]:
            a=np.floor(endpoints[name][i]*100)/100
            for r in [a,round(a+.01,2)]:record(f,name,r,bal.coeff(name,r))
    record(f,'G',37,bal.coeff('G',37))
# Model break tests
for tag,kw in [('one',dict(group=epochs*0)),('none',dict(start=np.zeros(7))),('prior70',dict(width=np.r_[np.ones(3),np.ones(4)*2])),
               ('sminus',dict(aux=np.r_[-1,np.zeros(6)])),('splus',dict(aux=np.r_[1,np.zeros(6)])),
               ('120',dict(keep=slice(None,95))),('18+54',dict(keep=slice(95,None))),('gap60',dict(keep=S>=56.1))]:
    def v(r):return fit(bal.coeff('G',r),**kw)[0]
    m=min(v(r) for r in [0,14,20,24,28,30,32,34])
    print('variation',tag,'chi0',v(0),'min',m,'UL',root(lambda r:v(r)-m,3.84,(57 if tag=='18+54' else 45)),flush=True)
for r in (20,28,40,100,2000):
    c,p,res=fit(bal.base,alt=bal.base-bal.coeff('K',r))
    y=np.loadtxt('data/yukawa.csv',delimiter=',',skiprows=1)
    print('Yukawa alpha',r,p[-1],np.linalg.pinv(res.jac.T@res.jac)[-1,-1]**.5,'Lee',y[np.argmin(abs(1000*y[:,0]-r)),1:3])
fine=Balance(True)
for name in 'NGEY':
    r=0 if name=='N' else endpoints[name][2]
    C=bal.coeff(name,r); D=fine.coeff(name,r)
    q,p,_=fit(C)
    print('refined',name,r,'chi2 shift',fit(D)[0]-q,'max torque change',max(abs(predict(C,p)[0]-predict(D,p)[0])),flush=True)
