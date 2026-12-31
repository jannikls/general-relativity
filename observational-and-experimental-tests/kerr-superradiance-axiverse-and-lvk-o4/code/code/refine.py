"""Refine weak signals from the binary64 scout. Nonrigorous seeding only."""
import math
from scout import *
from kg_kerr_arb import *
from concurrent.futures import ProcessPoolExecutor
def correct(u,a,m,nu):
    ctx.prec=150
    y=R(u); spin=R(a)
    k=2*y*y/(nu+(nu*nu+8*y*y).sqrt())
    z=(y*y-k*k).sqrt().mid()
    def f(w):
        A,B,U,V,E,F,s=[z.mid() for z in coeff(w,spin,y,m,False)]
        N=max(500,math.ceil(140/float(s.real)**2))
        T=(1-s*R(N).rsqrt()).mid()
        for n in range(N-1,0,-1):
            j=n*n;T=((j+n*E+F)/(2*j+n*U-V-(j+n*A+B)*T)).mid()
        return (V+B*T).mid()
    h=R('1e-16');v=f(z);L=((f(z+h)-v)/h).mid()
    z=(z-v/L).mid()
    z=(z-f(z)/L).mid()
    return float(z.imag), (2*z*z-y*y)/(y*y-z*z).sqrt()
def worker(e):
    m=int(e['m']);d=e['id']
    a=float(cases[d]['a']);need=float(e['threshold'])
    if d in ('NGC','Ark') or m==1:return e,[]
    if not e['cf_low']:
        if (d=='Fair' and m==4 or d=='OJ' and m>=3 or d=='MAXI'):
            # No meaningful binary64 maximum. Use a labeled test point.
            u=.94*m*a/(2*(1+sqrt(1-a*a)))
            z,w=solve(a,m,u,m+1 if d=='MAXI' else min(path(a,m),key=lambda q: abs(q[0]-u))[1])
            e['cf_peak_alpha']=e['cf_peak_wI']=''
            return e,[[d,m,'probe','%.12g'%u,'%.16g'%z.real,'%.16g'%z.imag]]
        return e,[]
    u=float(e['det_low'])*1.055
    p=path(a,m)
    def ev(u):
        z,_=solve(a,m,u,min(p,key=lambda q: abs(q[0]-u))[1])
        rate,nu=correct(u,a,m,C(z))
        return rate,nu
    old=None;power=4*m+5
    for _ in range(6):
        rate,_=ev(u);assert rate>0
        if abs(log(rate/need))<.00005:break
        if old:power=log(rate/old[1])/log(u/old[0])
        old=(u,rate)
        u*= (need/rate)**(1/power)
    else: raise ValueError(e)
    print(d,m,e['cf_low'],u,rate/need,flush=True)
    e['cf_low']=u
    rows=[]
    for f,label in [(0.998,'low_out'),(1.002,'low_in')]:
        v='%.12g'%(u*f)
        rate,nu=ev(float(v))
        rows.append([d,m,label,v,nu.real.mid().str(22,radius=False),nu.imag.mid().str(22,radius=False)])
    return e,rows
if __name__=='__main__':
    cases={r['id']:r for r in csv.DictReader(open('cases.csv'))}
    edges=list(csv.DictReader(open('edges.csv')))
    with open('second.csv','w') as stream,open('refined.csv','w') as s,ProcessPoolExecutor(4) as pool:
        w=csv.writer(stream);w.writerow('id m label alpha nuR nuI'.split())
        a=csv.DictWriter(s,fieldnames=list(edges[0]));a.writeheader()
        for e,rs in pool.map(worker,edges):
            a.writerow(e);w.writerows(rs)
