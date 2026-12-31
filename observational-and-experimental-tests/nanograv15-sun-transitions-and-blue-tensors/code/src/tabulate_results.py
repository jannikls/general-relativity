"""Produce LaTeX table bodies and a list of active inequalities from compact results."""
import csv,json,re,math
from pathlib import Path
if not __debug__: raise SystemExit('Run without -O')
out=Path('tables');out.mkdir(exist_ok=True)
def load(n):return json.load(open('results/'+n+'.json'))
def rows(n):return list(csv.DictReader(open('results/'+n+'.csv')))
def emit(n,data):
    with open(out/(n+'.tex'),'w') as f:
        for vs in data:
            print(' & '.join(str(v) if type(v)==str else '$'+str(v)+'$' for v in vs)+r'\\',file=f)
def m(x,k=3):return '$%.*f$'%(k,float(x))
e=rows('evidence')
z={(r['model'],r['variant']):r for r in e}
s=load('summary'); fit=load('fits'); p=load('posterior')
names=['Fixed slope','Free slope','Free sound peak','Free envelope peak','Hard cutoff','Pressureless tail','Thin sound, dark','Thin envelope, dark','Thin mixture, dark','Thin mixture, visible','Thin mixture, dark + binary','Relaxed sound, dark','Relaxed envelope, dark','Relaxed mixture, dark','Relaxed sound, visible','Relaxed envelope, visible','Relaxed mixture, visible','Relaxed mixture, dark + binary']
assert len(names)==len(s)==18 and len(z)==166
emit('primary',[[label,m(r['lnZ']),m(r['se_lnZ'],5) if float(r['se_lnZ'])>=1e-5 else '$<0.00001$',m(r['delta_bh']),m(r['delta_pl']),m(fit[k]['ll']),m(r['ESS'],0)] for k,label in zip(s,names) for r in [z[k,'hd14']]])
labels=['HD14','HD5','HD7','HD30','CP14','Radiation cap $0.226$','No radiation cut','KDE mixture','Unit power cap']
emit('stress',[[label]+[m(z[k,tag]['delta_bh']) for k in ['pl','shape_sw','hard','md','thin_mix_dr','relax_sw_dr','relax_mix_vis']] for tag,label in zip(['hd14','hd5','hd7','hd30','cp14','strict','noBudget','floor','perturbative'],labels)])
q=rows('frequencies')
v=[[float(y) for y in re.findall(r'\[([^ ]+) ',x)] for x in Path('receipts/interval.txt').read_text().splitlines() if x.startswith('bin ')]
assert len(v)==14
emit('witness',[[i+1,m(float(r['f_Hz'])*1e9,4)]+[m(float(r[u])*1e9,5) for u in ['q025','q500','q975']]+[m(y[0]*1e9,5),m(y[1],5),m(y[2]*1e9,5),m(y[3],5)] for i,(r,y) in enumerate(zip(q,v))])
emit('scores',[[i+1]+[m(r[k]) for k in ['bh','pl','thin_mix_dr','hard','md']] for i,r in enumerate(rows('bin_scores'))])
emit('thermal',[[r['N'],m(r['L'],4),m(r['sigma'],5),m(r['t'],6),m(r['beta_H'],2),m(load('arb_reference')['alphaD_'+r['N']].split()[0][1:],5),kind] for r,kind in zip(rows('lattice'),['Hybrid','Tabulated','Tabulated','Fit','Fit','Tabulated','Fit','Tabulated','Extrapolated'])])
emit('posterior',[[label]+['$'+',\\,'.join('%.2f'%v for v in p[k][u])+'$' for u in ('logr','n','logT')] for k,label in zip(['hard','hard_P1','md','md_P1'],['Hard','Hard, capped','Pressureless','Pressureless, capped'])])
emit('rank',[[n]+[m(r['weight'],4) for name in ['thin_mix_dr','relax_sw_dr','relax_sw_vis','relax_mix_vis'] for r in rows('rank') if r['N']==n and r['model']==name] for n in [r['N'] for r in rows('lattice')]])
emit('budget',[[label]+[m(p[name][u][1],4) for u in ('logT','logq','t','logb','dneff','gw')] for name,label in zip(['relax_sw_dr','relax_env_dr','relax_mix_dr','relax_sw_vis','relax_env_vis','relax_mix_vis'],['Sound, dark','Envelope, dark','Mixture, dark','Sound, visible','Envelope, visible','Mixture, visible'])])
a=load('window'); f0=299792458/(40*math.pi*3.0856775814913673e22)
for n in [*a['hard_all14_tilt_before_budget'],2.25]:
    coeff=[2.1e-9*float(r['transfer'])*(float(r['f_Hz'])/f0)**n for r in q[:14]]
    lo=max([(float(r['q025'])/k,i+1) for i,(r,k) in enumerate(zip(q,coeff))]+[(1e-24,0)])
    hi=min([(float(r['q975'])/k,i+1) for i,(r,k) in enumerate(zip(q,coeff))]+[(.036,0)])
    print('tilt',n,'lower (r,bin)',lo,'upper (r,bin)',hi,'width dex',math.log10(hi[0]/lo[0]))
print('edges nHz at fixed tilt',*[1e9*f0*(1/(r*2.1e-9))**(1/2.25) for r in [hi[0],1.35e-12,lo[0]]])
print('max edge power f14',float(q[13]['q975'])/float(q[13]['transfer']))
print('effective span years',1/float(q[0]['f_Hz'])/31557600)
print('dark and visible sound b medians',*[10**p['relax_sw_'+k]['logb'][1] for k in ('dr','vis')])
for name in s:
    print(name,'vs fixed, free',*[math.exp(s[name]['hd14']['logZ']-s[k]['hd14']['logZ']) for k in ['bh','pl']])
for name in ['hard','md']:
    print(name,'supported',p[name]['posterior_f14_supported'],'median P',p[name]['Pmax'][1])

