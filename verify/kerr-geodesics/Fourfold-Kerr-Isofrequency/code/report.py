"""Generate the manuscript's numerical block from successful proof and test runs."""
import csv, math
from decimal import Decimal as D, getcontext
from pathlib import Path
from flint import arb, ctx
from hunt_triple import SPIN, TARGET
from scan import SPINS, ECC, INCL
if not __debug__: raise RuntimeError("Enable assertions")
getcontext().prec=200
ctx.dps=200

def rows(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def rounded(ball,places,scientific=False):
    a=arb(ball)
    value=D(a.mid().str(90,radius=False))
    s=format(value,f'.{places}'+('e' if scientific else 'f'))
    unit=arb("1e"+str(D(s).as_tuple().exponent))
    assert abs(a-arb(s)) < unit/2, (s,a)
    if scientific:
        mant,exp=s.split('e')
        return mant+r'\times10^{'+str(int(exp))+'}'
    return s

block=[]
def emit(name,data):
    if isinstance(data,list):
        data='%\n'+'\n'.join(data)+'%'
        data+='\n'
    block.append('\\def\\'+name+'{'+str(data)+'}')

def table(values):
    return ' & '.join('$'+str(v)+'$' for v in values)+r' \\'

cert=rows('certificate')
orbits=rows('orbits')
assert len(cert)==len(orbits)==4
emit('Spin',str(D(SPIN)))
emit('Target',r',\,'.join(str(D(v)) for v in TARGET))
elements,constants,centers=[],[],[]
for i,(c,o) in enumerate(zip(cert,orbits),1):
    for k in 'pexELQ':
        assert arb(c[k]).overlaps(arb(o[k]))
    assert [D(o[k]) for k in ['Or','Ot','Op']]==list(map(D,TARGET))
    assert arb(c['q_bound'])<arb('1e-59')
    assert arb(c['correction_bound'])<arb('1e-150')
    assert arb(c['correction_bound'])+arb('1e-108')*arb(c['inverse_inf_bound'])<arb('1e-100')/4
    elements.append(table([i,*[rounded(c[k],10) for k in 'pex'],rounded(c['rp_minus_r3'],2,True)]))
    constants.append(table([i,*[rounded(c[k],9) for k in 'ELQ'],rounded(c['Gamma'],6),'+' if arb(c['J3'])>0 else '-']))
    for k in 'pex':
        s=o[k]
        assert len(s)<=160 and s[1]=='.'
        centers.append(r'\centerpair{'+k+'}{'+str(i)+'}{'+s[:80]+'}{'+s[80:]+'}')
emit('ElementRows',elements)
emit('ConstantRows',constants)
emit('CenterRows',centers)
emit('SmallGap',rounded(cert[-1]['rp_minus_r3'],2,True))
# Prove all three constants in the final box round as in the rational root test.
for k in 'ELQ':
    a=arb(cert[-1][k])
    v=float(orbits[-1][k])
    assert (arb(math.nextafter(v,-math.inf))+arb(v))/2<a<(arb(math.nextafter(v,math.inf))+arb(v))/2
s=rows('sensitivity')[0]
assert rounded(s['gap_lower'],2,True)==rounded(s['gap_upper'],2,True)
for key,name in [('gap_lower','Spurious'),('p_minus_psep','PSep'),('Rmid','MidDepth')]:
    emit(name,rounded(s[key],2,True))
c,w=rows('cusp')[0],rows('swallowtail')[0]
for row,exp in [(c,92),(w,118)]:
    assert arb(row['radius']).overlaps(arb('1e-'+str(exp)))
    assert arb(row['q_bound'])<arb('0.5') and arb(row['correction_bound'])<arb(row['radius'])/4
assert arb(c['x']).overlaps(arb('0.85'))
sing=[]
for key,label,places in [('p','p',12),('e','e',12),('x','x',12),('Or',r'\Omega_r',9),('minor','n_e',6),('detH',r'\det H',5),('detSystem',r'\det D_{\rm solve}S',4)]:
    sing.append(table([label,*[rounded(r[key],places,key=='detH') for r in (c,w)]]))
emit('SingularRows',sing)
emit('CuspBend',rounded(c['bend'],5))
emit('Fourth',rounded(w['fourth'],5))
emit('Third',rounded(arb(c['bend'])/arb(c['minor']),5))
trace=rows('trace')
crossings=[(D(l['e']),D(r['e'])) for l,r in zip(trace,trace[1:]) if D(l['phi_residual'])*D(r['phi_residual'])<0]
assert len(crossings)==4 and all(l<D(o['e'])<r for (l,r),o in zip(crossings,orbits))
emit('Crossings',r',\quad '.join('('+format(l,'.3f')+','+format(r,'.3f')+')' for l,r in crossings))
survey,folds=rows('survey'),rows('folds')
assert all(D(r['min_Mino_det_pex'])>0 for r in survey)
assert len({(r['a'],r['e'],r['x']) for r in folds})==len(folds)
assert len(survey)==len(SPINS)*len(ECC)*len(INCL)
for name,value in [('SpinCount',len(SPINS)),('MinSpin',min(SPINS)),('MaxSpin',max(SPINS)),('ECount',len(ECC)),('XCount',len(INCL)),('RayCount',len(survey)),('PointCount',33*len(survey)),('ChangeCount',sum(int(r['sign_changes']) for r in survey)),('FoldCount',len(folds))]:
    emit(name,str(value))
wbs=rows('wbs')
assert len(wbs)==6 and all(D(r['Op']).quantize(D('1e-13'))==D('0.14') for r in wbs)
new=[r for r in rows('integration') if r['id'].startswith('K')]
opp=rows('opposite')
for data,steps,key in [(new,{'.03','.024'},'id'),(opp,{'.023','.019'},'orbit')]:
    assert len(data)==8 and all({r['step'] for r in data if r[key].endswith(str(i))}==steps for i in range(1,5))
for name,data,keys,limit in [('WbsMax',wbs,['relative_error'],'3.1e-13'),('DirectMax',new,['max_relative_error'],'2e-54'),('ReverseMax',opp,['error','target_error'],'7e-62')]:
    worst=max(D(r[k]) for r in data for k in keys)
    print(name,worst,'<',limit)
    assert worst<D(limit)
    mant,power=limit.split('e')
    emit(name,mant+r'\times10^{'+power+'}')
output='\n'.join(block)+'\n'
Path('numbers.tex').write_text(output)
print(output,end='')
