from scout import *
from decimal import Decimal
rows=list(csv.DictReader(open('first.csv')))
cases={r['id']:r for r in csv.DictReader(open('cases.csv'))}
with open('tiles.csv','w') as stream:
    f=csv.DictWriter(stream,fieldnames=rows[0].keys());f.writeheader()
    for r in rows:
        if r['label']!='peak':continue
        if r['id']=='MAXI':f.writerow(r)
        if r['id'] not in ['M33','Ark'] or r['m']!='2':continue
        a=float(cases[r['id']]['a'])
        for j in range(-50,51):
            if j==0:continue
            u=str(Decimal(r['alpha'])+Decimal('0.00004')*j)
            v,w=solve(a,2,float(u),complex(float(r['nuR']),float(r['nuI'])))
            f.writerow(dict(r,alpha=u,nuR='%.16g'%v.real,nuI='%.16g'%v.imag))
