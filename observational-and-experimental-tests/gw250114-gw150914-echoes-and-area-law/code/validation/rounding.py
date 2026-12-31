"""Ball arithmetic on the recorded decimal projections, not on strain or noise.
Run from the root of the archive with python-flint installed.
"""
import csv, json, flint
from flint import arb, ctx, fmpz_poly
if not __debug__:
    raise RuntimeError("Enable assertions for verification")
ctx.prec=160
print("python-flint",flint.__version__,"precision",ctx.prec)
# Symbolic reduction of (1+s)^2 + chi^2 with chi^2=1-s^2.
s=fmpz_poly([0,1])
assert (1+s)**2+(1-s*s)==2*(1+s)
def rounded(v,decimal):
    n=len(decimal.split('.')[1])
    assert abs(v-arb(decimal)) < arb(1)/(2*10**n)
def records(file):
    with open("results/"+file+".csv") as f:
        return list(csv.DictReader(f))
tops=[]
trials=[]
for e,d,limit,p,pc in [('GW250114',1328,'0.12803','0.422439','65.23'),
                         ('GW150914',1433,'0.57085','0.420488','1.07')]:
    with open("results/"+e+"_echo.json") as f:
        pars=json.load(f,parse_float=str)
    sigma=min(map(arb,pars['singular']))
    assert sigma>0
    cells=records(e+"_delay_scan")
    assert len(cells)==2955
    computed=[]
    for r in cells:
        g=arb(r['second_ratio'])
        u=(arb(r['observed'])+arb(r['error90']))/((1+g*g).sqrt()*sigma)
        assert abs(u-arb(r['upper90'])) < arb('1e-14')
        computed.append(u)
    best=max(range(len(computed)),key=computed.__getitem__)
    top=computed[best]
    assert all(top>u for i,u in enumerate(computed) if i!=best)
    assert int(cells[best]['sample'])==d
    rounded(top,limit)
    tops.append(top)
    table=records(e+"_echo_trials")
    v=[arb(x['score']) for x in table]
    assert len(v)==1025 and all(x<v[-1] or x>v[-1] for x in v[:-1])
    rounded(arb(1+sum(x>v[-1] for x in v[:-1]))/1025,p)
    trials.append(v)
    with open("results/blind_"+e+"_recovery.json") as f:
        n=json.load(f)['by_amplitude']['0.1']['n']
    rounded(arb(n)*100/1024,pc)
    print(e,len(computed),"cell comparisons, maximum at",d,top)
rounded(tops[1]/tops[0],"4.45883")
a,b=trials
assert all(x<y or y<x for x,y in zip(a,b))
fam=[max(x,y) for x,y in zip(a,b)]
assert all(x<fam[-1] or x>fam[-1] for x in fam[:-1])
num=1+sum(x>fam[-1] for x in fam[:-1])
assert num==432
rounded(arb(num)/1025,"0.421463")
print("Pass. Unique maximizing cells, printed limits, ratio, recovery and ranks.")

