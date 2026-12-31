"""Cross-check hosts, isolate both analytic comparators and propagate conditional thresholds."""
import csv, json, math, sys
from pathlib import Path
from decimal import Decimal as D
from collections import defaultdict
from flint import arb as R, ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=256
root=Path(__file__).resolve().parents[1]
def read(n):return list(csv.DictReader(open(root/'data'/(n+'.csv'))))
def write(n,rows):
    with open(root/'results'/(n+'.csv'),'w') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def up(x):
    y=(x.upper()*R('1.000000001')).mid().str(12,radius=False)
    assert 0<x<R(y)
    return y
def down(x):
    y=(x.lower()*R('0.999999999')).mid().str(12,radius=False)
    assert 0<R(y)<x
    return y
def short(x):
    return '%.10g'%float(x)
def collect(n,hosts):
    allruns=defaultdict(list)
    for h in hosts:
        f=root/'logs'/(h+'_'+n+'.jsonl')
        with open(f) as stream:
            meta=json.loads(next(stream));assert meta['flint']=='0.9.0'
            assert meta['host']==h
            for r in map(json.loads,stream):
                assert 'fail' not in r,r
                assert float(r.get('ratio_bound',r.get('ratio_upper')))<.95
                assert r.get('maxrss',0)<(500000000 if h=='runA' else 500000)
                key=r['id'],r['m'],r['alpha']
                allruns[key].append((h,r['bits'],r))
    for k,l in allruns.items():
        assert sorted((h,b) for h,b,r in l)==sorted((h,b) for h in hosts for b in (256,512))
        ref=l[1][2]
        for h,b,r in l:
            if 'Im' in r:
                assert r['decision']==ref['decision'] and r['label']==ref['label']
                for z in ('Re','Im'):
                    assert abs(R(r[z])-R(ref[z]))<min(R(r['radius']),R(ref['radius']))
            else: assert r['width_divisor']==ref['width_divisor'] and r['wi_floor']==ref['wi_floor']
        yield k,ref
def analytic(a,m,need,divisor):
    # Dimensionless x=alpha/(m Omega). Cover [0,1] recursively.
    # No monotonicity assumption. Every unresolved box has fixed derivative sign.
    U=m*a/(2*(1+(1-a*a).sqrt()))
    fac=math.factorial;n=m+1;p=4*m+5
    coeff=R(2)**(4*m+2)*fac(n+m)/R(n)**(2*m+4)*(R(fac(m))/fac(2*m)/fac(2*m+1))**2/divisor
    def val(x):
        d=a*m*(1-x)
        P=d;der=-a*m
        for j in range(1,m+1):
            t=j*j*(1-a*a)+d*d
            der=der*t-P*2*d*a*m;P=P*t
        return coeff*(U*x)**p*P-need,p*P+x*der
    roots=[]
    def visit(l,h,depth=0):
        v,g=val(l.union(h))
        if not v.contains(0):return
        assert depth<100
        if l>0 and not g.contains(0):
            left=val(l)[0];right=val(h)[0]
            assert not left.contains(0) and not right.contains(0)
            if (left>0)==(right>0):return
            for _ in range(90):
                mid=(l+h)/2;y=val(mid)[0];assert not y.contains(0)
                if (y>0)==(left>0):l=mid
                else:h=mid
            roots.append(U*l.union(h));return
        mid=(l+h)/2;visit(l,mid,depth+1);visit(mid,h,depth+1)
    visit(R(0),R(1));assert len(roots) in (0,2)
    return roots
def clocks(d,m):
    a,M,t,da=map(R,(d['a'],d['M'],d['years'],d['delta']))
    g=R('4.925490947e-6')*M;unit=R('6.582119569e-16')/g
    N=R('8.35e75')*M*M*da/m;E=2*31557600*t/g
    return a,M,unit,N,E,N.log()/E
def floors(alpha,M,N,m,E,wi):
    # Critical F for no collapse before N. Then include the repetitive-cycle prescription.
    F=R('1.22e19')*(N*alpha**3/(R('5e78')*(M/10)**2*(m+1)**4)).sqrt()
    assert E*wi>N.log()
    def ok(q):return E*wi*q-(q*N).log()
    l=R('1e-30');h=R(1)
    assert l*N>3 and ok(l)<0 and ok(h)>0
    for _ in range(150):
        q=(l+h)/2
        if ok(q)>0:h=q
        elif ok(q)<0:l=q
        else:break
    assert ok(h)>0 and ok(l)<0 and h/l<R('1.00000001')
    return up(F),up(F*h.sqrt())
def main():
    cases={r['id']:r for r in read('cases')}
    edges=read('refined')+read('extra_edges')+read('dd_edges')
    assert len(edges)==64 and len(cases)==16
    hosts=['runA','runB','runC']
    pts={};seeds=[]
    for group in ('all',):
        runs=dict(collect(group,hosts))
        assert set(runs)=={(r['id'],int(r['m']),r['alpha']) for r in read(group)}
        for (_,m,u),r in runs.items():
            ident=r['id'];key=ident,m,r['label']
            assert key not in pts
            pts[key]=r
            a,M,unit,N,E,need=clocks(cases[ident],m)
            omega=R(r['Im'])+R(0,R(r['radius']))
            wr=R(r['Re'])+R(0,R(r['radius']))
            domain=R(u)+R(0,R(r['alpha_radius']))
            horizon=m*a/(2*(1+(1-a*a).sqrt()))
            assert 0<wr<domain
            if r['decision']=='fast':
                assert omega>need and wr<horizon
                fa,cy=floors(domain.upper(),M,N,m,E,omega.lower())
            else:
                assert omega<need
                fa=cy=''
            seeds.append({k:r[k] for k in ('id','m','label','alpha','alpha_radius','Re','Im','radius','decision','N')}|dict(mu_eV=short(unit*R(u)),fa_no_collapse_GeV=fa,fa_cycles_GeV=cy))
    write('witnesses',sorted(seeds,key=lambda r:(r['id'],r['m'],D(r['alpha']))))
    strips=defaultdict(list)
    for code in ('strip','extra_strip','dd_strip','tiles'):
        for (i,m,u),r in collect(code,hosts):
            w=D('0.00002')/r['width_divisor']
            strips[i,m].append((D(u)-w,D(u)+w,D(r['wi_floor'])))
    ranges=[];results=[];brackets=[];shifts=[]
    for e in edges:
        i=e['id'];m=int(e['m']);d=cases[i];a,M,k,N,E,need=clocks(d,m)
        assert abs(need/R(e['threshold'])-1)<R('1e-12')
        assert sorted({r[2] for r in pts if r[:2]==(i,m)})==sorted((['low_in','low_out','high_in','high_out'] if e['cf_low'] else [])+['peak' if (i,m,'peak') in pts else 'probe'])
        bench=pts.get((i,m,'peak'),pts.get((i,m,'probe')))
        found=bool(e['cf_low'])
        assert (bench['decision']=='fast')==found==((i,m) in strips)
        if found:
            tiles=sorted(strips[i,m])
            assert all(l[1]>=r[0] for l,r in zip(tiles,tiles[1:])),(i,m)
            lo=R(str(tiles[0][0]));hi=R(str(tiles[-1][1]));wi=R(str(min(v[2] for v in tiles)))
            top,cy=floors(hi,M,N,m,E,wi)
            ranges.append(dict(id=i,m=m,tiles=len(tiles),alpha_lo=tiles[0][0],alpha_hi=tiles[-1][1],mu_lo_eV=up(k*lo),mu_hi_eV=down(k*hi),wi_floor=short(wi),fa_no_collapse_GeV=top,fa_cycles_GeV=cy))
            assert R(ranges[-1]['mu_lo_eV'])<R(ranges[-1]['mu_hi_eV'])
            for edge in ['low','high']:
                inside=pts[i,m,edge+'_in'];outside=pts[i,m,edge+'_out']
                assert inside['decision']=='fast' and outside['decision']=='slow'
                left,right=sorted(map(R,[inside['alpha'],outside['alpha']]))
                assert left<R(e['cf_'+edge])<right
                brackets.append(dict(id=i,m=m,edge=edge,slow_alpha=outside['alpha'],fast_alpha=inside['alpha'],slow_eV=short(R(outside['alpha'])*k),fast_eV=short(R(inside['alpha'])*k)))
        row=dict(id=i,m=m,wi_needed=short(need),test_alpha=bench['alpha'],test_wi=short(R(bench['Im'])),test_radius=bench['radius'],decision=bench['decision'])
        for edge in ['low','high']:row['CF_'+edge+'_eV']=short(R(e['cf_'+edge])*k) if found else ''
        for form,divisor in [('printed',1),('half',2)]:
            roots=analytic(a,m,need,divisor)
            if divisor==1:
                assert bool(roots)==bool(e['det_low'])
                if roots:assert abs(roots[0]-R(e['det_low']))<R('1e-7') and abs(roots[1]-R(e['det_high']))<R('1e-7')
            for j,edge in enumerate(['low','high']):
                row[form+'_'+edge+'_eV']=short(roots[j]*k) if roots else ''
                row[form+'_'+edge+'_pct']=short(100*(R(e['cf_'+edge])/roots[j]-1)) if roots and found else ''
        if m==1:
            low=(48*need/a).root(9);high=a/(2*(1+(1-a*a).sqrt()))
            shifts.append(dict(id=i,leading_lo=short(low*k),leading_hi=short(high*k),opens=bool(low<high),
               CF_lo=row['CF_low_eV'],CF_hi=row['CF_high_eV'],
               shift_low_pct=short(100*(R(e['cf_low'])/low-1)) if found and low<high else '',
               shift_high_pct=short(100*(R(e['cf_high'])/high-1)) if found and low<high else ''))
        results.append(row)
    write('bands',results);write('certified_intervals',ranges);write('edge_tests',brackets);write('leading_211',shifts)
    assert len(pts)==232 and len(ranges)==42 and sum(r['tiles'] for r in ranges)==242
    print('PASS 16 scenarios x 4 sectors,',len(pts),'witnesses,',len(brackets),'two-sided tests,',len(ranges),'continuous intervals, 242 pieces, 3 hosts x 2 precisions')
if __name__=='__main__':main()
