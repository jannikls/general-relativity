"""Use the fitted roots only to select decimal tests. The proof uses fresh point intervals."""
from decimal import Decimal as D, localcontext
import csv,sys
from pathlib import Path
import products as pr
import bernstein as bn

def choices():
    d=pr.records('proof')['dct']
    out=[]
    with localcontext() as ctx:
        ctx.prec=64
        for row in csv.DictReader(open('extrema.csv')):
            if row['test']!='interpolant':continue
            u,v=row['quantity'].split('_',1)
            t,s=v.split('_',1)
            name=u+'_'+t
            x,y=[bn.power(q) for q in d['coeff'][name]]
            p=bn.diff(bn.add(bn.mul(x,x),bn.mul(y,y))) if s=='magnitude' else y if s=='Im_zeros' else bn.diff(y)
            def value(t):
                z=D(0)
                for k in p[::-1]:z=t*z+k
                return z
            a,b=[D(row['index_'+j])/2048-1 for j in ('lo','hi')]
            u=value(a)
            if u*value(b)>=0:raise ValueError('bracket',row)
            for _ in range(120):
                m=(a+b)/2
                if u*value(m)>0:a=m
                else:b=m
            h=((1+m)*D(1999).ln()/2).exp()
            z=((h-1)/(h+1)).quantize(D('1e-12'))
            e=D('1e-10') if s=='Im_zeros' else D('1e-6')
            spins=[format(k,'f') for k in ([z-e,z+e] if s=='Im_zeros' else [z-e,z,z+e])]
            out.append((name,s,row['type'],spins))
    return out

def positions():
    return [t for *_,r in choices() for t in r]

def table():
    from literature import csvtext
    records=pr.records('targets')
    if set(positions())!=records.keys():raise ValueError('incomplete independent grid')
    data=[['series','observable','event','a_lower','a_interior','a_upper','value_lower_spin','value_interior_spin','value_upper_spin','strict_margin_units_1e-34']]
    for name,s,kind,spins in choices():
        j=2 if s=='magnitude' else 1
        z=[records[a][name][j] for a in spins]
        lo,hi=z[0],z[-1]
        if kind=='rising':m=min(-lo[1],hi[0])
        if kind=='falling':m=min(lo[0],-hi[1])
        if kind=='max':m=z[1][0]-max(lo[1],hi[1])
        if kind=='min':m=min(lo[0],hi[0])-z[1][1]
        if m<=0:raise ValueError('strict sign',name,spins)
        def pair(t):return '['+str(t[0])+','+str(t[1])+']'
        data.append([name,'abs' if j==2 else 'Im',kind,spins[0],spins[1] if len(z)==3 else '',spins[-1],
                     pair(lo),pair(z[1]) if len(z)==3 else '',pair(hi),m])
    return csvtext(data)

def errors():
    from literature import csvtext
    test=pr.records('proof')['dct']['residual']
    targets=pr.records('links')['check']
    rows=[['series','comparison_grid_size','comparison_grid_abs_error_upper','target_grid_size','target_grid_abs_error_upper']]
    for k in sorted(test):
        bound=max(x['residual'][k] for x in targets.values())
        rows.append([k,29 if k.startswith(('S5','S6')) else 68,str(test[k])+'e-22',len(targets),str(bound)+'e-22'])
    return csvtext(rows)

if __name__=='__main__':
    if sys.argv[1:]==['--table']:
        Path('witnesses.csv').write_text(table())
        Path('fit_errors.csv').write_text(errors())
    elif not sys.argv[1:]:print(' '.join(positions()))
    else:raise SystemExit('use --table to export checks')
