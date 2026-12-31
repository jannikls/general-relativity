"""Reconstruct the numerical reading order of the typeset edition.
Usage from package root: python3 -B validation/printed_values.py text.txt manuscript.bbl
Use pdftotext -raw. Scalar token magnitudes include embedded digits, references and ticks.
"""
import csv,json,sys,re,math
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
text=Path(sys.argv[1]).read_text()
bbl=Path(sys.argv[2]).read_text()
pages=text.strip().split('\f')
assert len(pages)==30
def tokens(s):
    # Positive superscripts and two coordinate intervals joined by the extractor.
    s=s.replace("1021\n","10 21\n").replace("× 1010.","× 10 10.")
    s=s.replace("196,111)","196 111)").replace("196,110]","196 110]")
    return [v.replace(',','') for v in re.findall(r'\d+(?:,\d{3})*(?:\.\d+)?',s)]
def data(f):return json.loads(Path('results/'+f+'.json').read_text())
def rows(f):return list(csv.reader(open(f+'.csv')))[1:]
ev=['GW250114','GW150914']
E=[data(e+'_echo') for e in ev]
D=[json.loads(Path('data/'+e+'_dq.json').read_text()) for e in ev]
B=[data('blind_'+e+'_recovery') for e in ev]
S=[data(e+'_stress') for e in ev]
P=[data(e+'_parity') for e in ev]
K=[data(e+'_ring') for e in ev]
C=[data('catalog')[e] for e in ev]
F=data('echo_family')
L=data('GW250114_split_areas')
M=rows('PROVENANCE')
log=Path('certificates/reproduction.txt').read_text().splitlines()
def matches(p):return [x for x in log if p in x]
def field(p,k=-1):return [float(x.split()[k]) for x in matches(p)]
def fixed(x,n):return f'{abs(x):.{n}f}'
def arr(a,func,n=0):return ' '.join(fixed(func(t),n) for t in a)
def echo(func,n=0):return arr(E,func,n)
def par(func,n=0):return arr(P,func,n)
def both(func,n=0):return arr(K,func,n)
def trial(i,a):return B[i]['by_amplitude'][str(float(a))]
def hit(a,k='n'):return ' '.join(str(trial(i,a)[k]) for i in range(2))
def pc(i):return fixed(trial(i,.1)['n']*100/1024,2)
def R(x):return x['ge']+1
def seq(*x):return ' '.join(str(t) for t in x)
def val(ref,*x):return (ref,seq(*x))
def calc(*x):return val('echo, blind recovery and family tables',*x)
def obs(*x):return val('reproduction.txt and control calculations',*x)
def ring(*x):return val('ring fits, powers and refits',*x)
def area(*x):return val('catalog, split areas and fitted area ratios',*x)
def sky(*x):return val('polarization summaries',*x)
def setup(*x):return val('analysis inputs, design and arithmetic',*x)
def cite(*x):return val('reference numbering and identifiers',*x)
def plot(*x):return val('plot scale and keys',*x)
def part(n,*args):
    out=[]
    if n!=1:out.append((str(n),'folio'))
    for t in args:
        lab,v=t if isinstance(t,tuple) else ('notation, indices and equation numbering',str(t))
        for a in v.split():
            if a in ['250114','150914']:lab2='GWOSC event identifier'
            else:lab2=lab
            out.append((a,lab2))
    expected[n]=out
expected={}
events='250114 150914'
N=F['n']
den=N+1
p=echo(lambda x:x['main']['p'],6)
flip=echo(lambda x:R(x['flip']))
end=echo(lambda x:x['upper90'],5)
fam=seq(R(F),den,fixed(F['p'],6))
corr=field('regressed Hz')[:6]
lines=field('fraction of predicted projection variance')[:2]
trials=[rows('results/'+e+'_echo_trials') for e in ev]
extremes=sorted((float(x[1]),int(x[0])) for x in trials[0][:-1])[::-1]
far=fixed(extremes[0][0],3)
part(1,events,val('issue date',31,2026),calc(N,p.split()[0],250114,p.split()[1],150914,fam,'0.10',pc(0),pc(1),90,end),setup(60),'250114 250114 250114 150914 150914',cite(1,2),250114,cite(3,4),'1 1')
part(2,events,calc(echo(lambda x:x['main']['observed'],5),echo(lambda x:x['main']['background_05_50_95'][1],5),echo(lambda x:R(x['main'])),p,1,flip,'0.10',hit(.1),'0.10',hit(.1,'within_8_samples'),90,end,F['ge'],fam),'1 150914 250114',obs(fixed(corr[0],3),fixed(corr[3],3),60,arr(lines,lambda x:100*x),far),setup(90,90),250114)
part(3,cite(3,5,6),'1 1 1',cite('7 8 9 10 11 250114 12 231226 13 14 250114 2026 15'))
part(4,cite('150914 16 17 18 250114 3 4 19 20 21 22 23 24 25 26 27'),setup('4096 5 4096 250114 10 21 0',events,1),cite(28),setup('6.9 150914 29'))
dq=lambda k:arr(D,lambda x:x[k])
secs=lambda d:arr(D,lambda x:sum(b-a for a,b in x[d]))
near=[min(abs(int(x[1])-d['origin_integer_gps']) for x in rows('data/'+e+'_trials')) for d,e in zip(D,ev)]
part(5,'1 1',events,setup('1420877824 1126256640',dq('origin_integer_gps'),'1 0.2190 0.4230 1 0.2165 0.4161',*(v for d in D for v in d['origin_offset_samples']),dq('psd_start'),dq('psd_end'),1,secs('H'),1,secs('L'),dq('coincident_seconds'),dq('eligible'),N,N,*near),cite('250114 29 2.1 30 7 4 31 150914'),area(arr(C,lambda x:x['n'])),cite(29),events,setup(*[seq(1+i%2,echo(lambda x:x['parameters'][i],5)) for i in range(4)],both(lambda x:x['reference_mass'],5),both(lambda x:x['reference_spin'],5),3,both(lambda x:x['M_ms'],5),'256 32 256 5',sum(int(r[1]) for r in M)))
part(6,setup('12 134 128',N,'59114 59115 250114'),'1 0 2 1 2 2 2',setup('4 0.25 63 63 63 32 1 3 10 12 63 4 10 42 63 63'))
dmin,dmax=[x*4096 for x in E[0]['lag_range']]
cells=int(dmax-dmin+1)*3
part(7,'1 2 2 0 0 2 3 3',setup('0.18 0.42',int(dmin),int(dmax),'4 0.5 0 0.5 5',cells//3,cells,fixed(dmin*1000/4096,2),fixed(dmax*1000/4096,2)),'7 1 2 2 4 1 1 1 6')
part(8,setup('1.616255 10 35',arr(C,lambda x:x['delay_s'][1]*1000,2)),'1 0 2 2',setup('32 18 2 2 560 120 7 50 440 2 4 8 2 10 32 9 164 164 0.6 1 2 1 331 9'),cite(33),setup('20 400 24 532 2 10 0.28 307 196 111 11 2 1 150914 1 2 637 1 2 12'))
part(9,'13 2',events,calc(*[echo(lambda x:x['primary_fit'][d]['coeff'][c],5) for d in range(2) for c in range(2)],*[seq(1,echo(lambda x:x['primary_fit'][d]['norm'],5)) for d in range(2)],*[echo(lambda x:x['singular'][i],5) for i in range(2)]),'2 1 2 14 2 15 1 15 1 2 1 2 10',setup('737 637 1 2 2 165 196 110 165 165 526 440 211 3882 24 165 189 967 970142 250114 970143 150914'))
lag=lambda i:int(E[i]['lag']*4096)
n1,n2,bothpass=map(int,matches('first only, second only')[0].split()[-3:])
wins=sum(float(a[1])<float(b[1]) for a,b in zip(trials[0][:-1],trials[1][:-1]))
part(10,'0 2 2',setup(1,N*5,N),'1 1 1 1 1 2 1',events,'3 2',calc(250114,lag(0),'0.5',150914,lag(1),'0.5',R(E[0]['main']),den,R(E[1]['main']),den,1,90,*[seq(*[fixed(x['main']['background_05_50_95'][k],5) for k in (0,2)],e[2:]) for x,e in zip(E,ev)],fixed(F['observed'],5),250114,n2,150914,n1,n2,bothpass,F['ge']),'2 1',calc(wins,N,150914))
part(11,events,plot('0 25 50 75 100 0 25 50 75 100 3 5 7 9 11 13'),calc(echo(lambda x:x['main']['observed'],2),far),plot('0 0.1 0.2 0.3 0.4 0.5'),calc(pc(0),pc(1)),'1 250114 250114',calc(n2+bothpass,n2+bothpass+1,n1+n2+2*bothpass+1),setup('0 0.99 1',math.ceil(.99*den),'4 0 5',fixed(8000/4096,3),'0.10'))
hits=[]
for a in [0,.05,.1,.2,.5]:
    hits.append(fixed(a,2) if a else '0')
    for i in range(2):
        hits.append(trial(i,a)['n'])
        if a:hits.append(trial(i,a)['within_8_samples'])
part(12,calc(*[seq(trial(i,.1)['n'],N,pc(i)) for i in range(2)],'250114 150914 0.05 150914',N,arr(B,lambda x:x['threshold'],6),events,*hits),'0 1.25 250114 150914 1 1',calc(echo(lambda x:x['flip']['observed'],5),*[seq(R(x['flip']),den) for x in E]),'250114 1 2 6',setup('1 2 1200 0.5'),calc(echo(lambda x:x['noiseless_check'][0],5),1,arr(S,lambda x:x['relative_score']['flip']*100,1),1,*[arr(S,lambda x:x['relative_score'][k]*100,1) for k in ['1ms','2ms']]))
env=[max(rows('results/'+e+'_delay_scan'),key=lambda x:float(x[-1])) for e in ev]
part(13,setup('0.90 1',math.ceil(.9*den)),'1 2 1 2 2 1 2 3 90 4 1 2 0 0 90',calc(E[0]['order'],den),'5 0 1 2 0 1 1 1 2 0 0 2 0 2 0 6 0 90',setup(cells,90),events,calc(lag(0),lag(1),*[arr(env,lambda x:float(x[k]),n) for k,n in enumerate([0,1,6,6])],90,end),events,'1 0.5')
ratio=E[1]['upper90']/E[0]['upper90']
part(14,'150914 90 150914 90 250114',calc(fixed(ratio,5)),7,250114,calc(fixed(ratio,1),150914,'0.50',trial(1,.5)['n']),'90 90 1 2')

tone=matches('regressed Hz')
ts=lambda i:seq(fixed(float(tone[i].split()[-1]),3),tone[i].split()[-3])
part(15,'2 1 2',obs('59.75 60 60.25',arr(lines,lambda x:100*x,2)),'60 1 1 1',obs(*[seq(int(n),ev[i][2:]) for i,n in enumerate(field('adjacent n, correlation',-2))],den,events,ts(0),ts(3),60,ts(1),ts(4),'60 180',ts(2),ts(5)),setup('211 3882'),'1 3',obs('60 250114 180 60',*[fixed(float(tone[i].split()[-2]),2) for i in [7,10]],*[tone[i].split()[-3] for i in [7,10]]))
quarters=matches('time span rel.')
def quarter(i):
    t=quarters[i].split()
    return seq(i%4+1,t[-3],fixed(field('leave-quarter-out mean',-2)[i]*100,2),fixed(float(t[-2]),5))
phase=rows('results/blind_GW250114_key')
score=rows('results/blind_GW250114_scores')
index=extremes[0][1]
glitch=[seq(fixed(float(a[1]),2),int(float(a[2])),int(float(b[1]))) for a,b in sorted(zip(phase,score),key=lambda ab:float(ab[0][1])) if int(float(a[0]))==index and float(a[1])>=.2]
det=matches('965 1420878785')[0].split('[')[1].strip(']').split()
part(16,250114,obs(index,rows('data/GW250114_trials')[index][1],far,fixed(extremes[1][0],3),1,1,arr(det,float,2),250114,*glitch,arr(field('drop one largest'),float,6)),obs(512,S[0]['order'],512,arr(S,lambda x:x['random_cell_inside']),arr(S,lambda x:x['fraction_inside_by_template'][1],5)),setup(256,768,math.ceil(.9*769),257),obs(250114,*map(quarter,range(4)),150914,*map(quarter,range(4,8)),250114,fixed(field('leave-quarter-out mean')[0]*100,2),'0.10 0.50 1',int(min(field('coverage true cell, envelope'))),256))
th=matches('4s thinning')
part(17,obs(*[seq(t.split()[-2],int(t.split()[-3])+1) for t in th],arr(field('4s thinning'),float,5)),'1 255 2',setup(256,fixed(256000/4096,1),'4 6 8 10.5 12 16 20 3 254 256 1 2 1 0 0.1 200 350 3 0 4 2 4 5 254 2 6 7 2'))
white=[w for x in K for w in x['white']]
worst=lambda k:max(w[k] for w in white)
assert worst('cholesky_relative_error')<4.55e-16 and worst('whitened_cov_max_error')<3.14e-9 and max(field('cov conditioning'))<9.61e-9
part(18,'1 8 2 2',ring(fixed(worst('condition')/1e10,2),'10 10'),'9 1 10',ring('4.55 10 16 3.14 10 9 9.61 10 9'),'8 2 2 0 1 220 221 2 2 11',events,ring(*[seq(220+i,both(lambda x:x['modes_Hz_s'][i][j]*1000**j,2+j)) for i in range(2) for j in range(2)]),'0 1')
cuts=['4','6','8','10.5','12','16','20']
def fit(i,s):return K[i]['fits'][str(s)]
def delta(i,s):return fit(i,s)['delta']
def row(s):
    return seq(s,fit(0,s)['start_sample'],*[seq(fixed(delta(i,s)['observed'],2),R(delta(i,s))) for i in range(2)])
famr=data('ring_family')
part(19,'0 0 2 2 12 01 0 1 2 2 13 01 0 14 0 1 1',ring(den,events,*map(row,cuts),10.5,14,fixed(fit(0,10.5)['start_ms'],3),both(lambda x:x['fits']['10.5']['power220']['observed'],2),N,fixed(famr['power220']['observed'],2),R(famr['power220']),den,250114,6,fixed(delta(0,6)['observed'],2),fixed(delta(0,10.5)['observed'],2),10.5,150914,fixed(delta(1,4)['observed'],2),R(famr['delta']),den,250114,*matches('top delta')[0].split('[')[2].split()[:2]),setup('40 100 0.5 0.95 0.01 121 96',K[0]['grid_points']),'01 0 1')
def gain(i,t):return fit(i,t)['free_gain_vs_injected_single']
a,b=[fit(0,6)[name] for name in ['220','220+221']]
part(20,events,plot('0 20 40 60 80',*cuts),ring(fixed(delta(0,6)['observed'],2),fixed(delta(0,10.5)['observed'],2)),plot('0 10 20 30'),ring(*[R(gain(i,t)) for t in (6,10.5) for i in (0,1)],'6 10.5 2 95',den),'01 0 2',ring(6,250114,fixed(a['fixed_to_free_gain'],2),fixed(b['fixed_to_free_gain'],2),a['best_mass'],a['best_spin'],int(b['best_mass']),b['best_spin']),'0 0 14 1 6 10.5 8 250114 2 150914')
def fitrow(i,t):
    v=gain(i,t)
    return seq(t,fixed(v['observed'],2),*[fixed(x,2) for x in v['background_05_50_95'][::2]],R(v),fit(i,t)['single_injection_refits']['boundary_count'])
assert all(fit(i,10.5)['220']['best_mass']==72 for i in [0,1])
part(21,ring(72,both(lambda x:x['fits']['10.5']['220']['best_spin'],2),both(lambda x:x['fits']['10.5']['220']['fitted_modes_Hz_s'][0][0],2),90,*[seq('150914' if i else '',arr(fit(i,10.5)['single_injection_refits']['mass_spin_ratio'][::2],lambda x:x[0],1+2*i)) for i in [0,1]],95,*[seq(ev[i][2:],fitrow(i,6),fitrow(i,10.5)) for i in [0,1]],10.5,150914,fit(1,10.5)['220+221']['best_mass'],fit(1,10.5)['220+221']['best_spin'],221),cite(4,19,21),'1 1 2 4 2 2 8 2 1 1 2 1 5 1 1 2 2 2')
keys=['220_10.5M','220+221_6M','pyRing']
part(22,'1 250114 5 95',area(*[seq(e[2:],arr(c['IMR_area_ratio'],float,5)) for e,c in zip(ev,C)],*[seq(name,arr(L[k]['ratio'],float,5)) for name,k in zip(['220 10.5','220 221 6',''],keys)],*[both(lambda x:x['fits'][t][m]['area_over_IMR_initial_median'],5) for t,m in [('10.5','220'),('6','220+221')]]),'1 2 0 2 1 3 250114 40',cite(3,29),area(L['initial_n']),'1 1 1 1 4')
part(23,'1 250114 4',area(L['initial_n'],*[seq(name,L[k]['final_n'],L[k]['pairs'],L[k]['nonincreasing']) for name,k in zip(['220','220 221',''],keys)],sum(L[k]['pairs'] for k in keys)),150914,cite(6),1,sky(*[par(lambda x:x[m]['offset_from_pi_rad'],3) for m in ['primary','ring220']]),'2 2 2 2 2 2 2 2 3 1 1')
part(24,'4 2 2 1 4 1 1 1 5',sky(par(lambda x:x['delay_ms'][1],4)),setup('1 1 1 32 6 6 7 1 220 2 220 6'),sky(par(lambda x:x['condition'][1],2),par(lambda x:x['condition_max'],1)),setup('6681 6682'),250114)
part(25,events,plot('1 1.3 1.6 1.9 2.2 220 220 221 1 2 1 0.5 0 0.5 1 220 220 3 95 250114 0'),events,sky(par(lambda x:x['n']),par(lambda x:x['primary']['sky_cond_le_10']['n']),*[par(lambda x:x[m][j]['positive_count']) for m in ['primary','ring220'] for j in ['fixed_delay','sky','plus_noise','sky_cond_le_10']],150914,*[seq(fixed(y['primary']['sky']['V_I'][1],3),e[2:]) for e,y in zip(ev,P)]),3,cite(24,25))
part(26,'3 0.10',events,calc(R(F),den,end),250114,cite('26 27 32 16877102 6513631 29 30'))
dec=matches(' decimate 9 s')
kai=matches(' kaiser 9 s')
assert len(dec)==len(kai)==4 and min(float(x.split()[-3]) for x in dec)>.999999999
def channel(i):
    m,exp=('%0.2e'%float(dec[i].split()[-2])).split('e')
    return seq(ev[i//2][2:] if i%2==0 else '',1,m,10,abs(int(exp)),fixed(float(kai[i].split()[-2]),5))
part(27,setup('4 16 5 16384 13 40 550 2 2 1'),obs('0.999999999 4',*map(channel,range(4)),4,arr(field('16k refitted event',-5),float,8)),events,'1 150914 1 4')
er=field('blind max |score error|',-2)
assert er[0]<4.59e-10 and er[1]<1.59e-12 and max(field('refit gain rank, boundaries'))<5.01e-5
assert max(float(x.split()[3]) for x in matches('_scores.csv max abs'))<6.4e-11
part(28,'1 1 1',obs(int(sum(field('blind max |score error|'))),'4.59 10 10 1.59 10 12',cells*2,24,2,'5.01 10 5 3',int(matches('files 18 byte-identical')[0].split()[0]),'2 10 6 6.4 10 11'))
refs=[]
for i,item in enumerate(re.split(r'\\bibitem\{[^}]+\}',bbl)[1:],1):
    refs.extend([str(i)]+tokens(re.sub(r'\\href\{[^}]*\}','',item)))
assert i==33
split=refs.index('2610.09503')
part(29,cite(*refs[:split]))
part(30,cite(*refs[split:]))
output=[]
for n,s in enumerate(pages,1):
    actual=tokens(s)
    target=[t[0] for t in expected[n]]
    if target!=actual:
        import difflib
        print(n,len(target),len(actual),[(k,target[a:b],actual[c:d]) for k,a,b,c,d in difflib.SequenceMatcher(None,target,actual,autojunk=False).get_opcodes() if k!='equal'],file=sys.stderr)
        continue
    for j,(value,ref) in enumerate(expected[n],1):
        output.append([n,j,value,ref])
assert len(output)==sum(len(tokens(p)) for p in pages)
print('Verified',len(output),'numerical tokens on',len(pages),'pages',file=sys.stderr)
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow(['page','ordinal','numeric_token','basis'])
w.writerows(output)
