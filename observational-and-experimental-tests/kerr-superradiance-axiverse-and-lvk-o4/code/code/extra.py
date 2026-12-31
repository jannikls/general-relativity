from refine import *
import refine
refine.cases={r['id']:r for r in csv.DictReader(open('extra.csv'))}
def more(p):
    d,m=p
    e,rs=scan(d,m)
    edge=dict(zip('id m threshold cf_low cf_high cf_peak_alpha cf_peak_wI det_low det_high det_peak_alpha det_peak_wI'.split(),e))
    if d['id']=='M87' and m>=3:
        a=float(d['a']);u=.94*m*a/(2*(1+sqrt(1-a*a)))
        z,w=solve(a,m,u,min(path(a,m),key=lambda q: abs(q[0]-u))[1])
        edge['cf_peak_alpha']=edge['cf_peak_wI']=''
        rs=[[d['id'],m,'probe','%.12g'%u,'%.16g'%z.real,'%.16g'%z.imag]]
    if m>1 and e[7] and e[3] and d['id'] in ['M33low','CygShort']:
        edge,lr=worker(edge)
        rs=lr+[x for x in rs if not x[2].startswith('low')]
    return edge,rs
if __name__=='__main__':
    with open('extra_edges.csv','w') as fe,open('third.csv','w') as fs,ProcessPoolExecutor(4) as pool:
        E=csv.writer(fe);S=csv.writer(fs)
        E.writerow('id m threshold cf_low cf_high cf_peak_alpha cf_peak_wI det_low det_high det_peak_alpha det_peak_wI'.split())
        S.writerow('id m label alpha nuR nuI'.split())
        for edge,rs in pool.map(more,[(d,m) for d in refine.cases.values() for m in range(1,5)]):
            E.writerow(edge.values());S.writerows(rs);print(edge,flush=True)
