"""Generate coordinates of the three illustrations from decimal models."""
from bounds import *
order=['grav','pg','light','photon','full','scalar']
for i,f in enumerate(order):
    tab=tables[f,'QA']
    p,b,e=[float(isolate(tab,j)[0].mid()) for j in range(3)]
    print('LADDER',i,round(2500*(min(p,e)-.84),5),round(36000*(p-min(p,e)),5),round(36000*(b-min(p,e)),5),round(36000*(e-min(p,e)),5))
for f,start,delta in [('pg','0.8715','0.0025'),('scalar','0.9482','0.00125')]:
    tab=tables[f,'QA']
    for i in range(101):
        a=B(start)+B(delta)*i/100
        k=max(0,min(5,sum(a>r[0] for r in tab)-2))
        m=interp(tab[k:k+4],a)[0]
        u,v=[float(endpoint(a,m,j).mid())*1e5 for j in (0,2)]
        print('TRACE',f,i,round(u,8),round(v,8))
s='0.872700'
d=fixed['pg','D',s]
g=fixed['pg','Q',s]
alt=[g[0]]
r=B(99)/100*g[0]
for j in range(1,17):
    r=r*(14-2*j)/(13+2*j)
    alt.append(r)
modes=[solve(B(s),m)[0] for m in [d,[x+y-z for x,y,z in zip(d,alt,g)]]]
for i in range(91):
    t=(i*pi/180).cos()**2
    print('SHAPE',i,*[round(float(sum(c*t**j for j,c in enumerate(z)).mid())*1e4,8) for z in modes])
