"""Reproduce the numeric display crosswalk, using the printed intervals and independent outputs."""
from pathlib import Path
import math,re,sys
from decimal import Decimal as D, getcontext,ROUND_CEILING,ROUND_FLOOR
from statistics import NormalDist
getcontext().prec=60
labels={}
def bind(t,source,reference='',mode='nearest'):
    assert t not in labels,(t,source,labels.get(t))
    labels[t]=(source,str(reference),mode)
def check(t,v,label,mode='nearest'):
    d=D(str(v)); unit=D(1).scaleb(D(t).as_tuple().exponent)
    if mode=='nearest': assert abs(D(t)-d)<=unit/2,(t,d,label)
    else: assert d.quantize(unit,rounding={'above':ROUND_CEILING,'below':ROUND_FLOOR}[mode])==D(t),(t,d,label)
    bind(t.lstrip('-'),label,d,mode)
def cite(tag,s):
    for x in s.split():bind(x,tag,x,'input, convention or reference')
def lines(f,prefix):
    return [l for l in Path(f).read_text().splitlines() if l.startswith(prefix)]
def row(file,prefix,j=0):
    return lines('logs/'+file+'.log',prefix)[j]
def series(text,vals,src):
    assert len(text.split())==len(vals),(src,vals)
    for t,v in zip(text.split(),vals):
        if t!='_':check(t,v,src)
def nums(s):
    return re.findall(r'[-+]?\d+\.\d+(?:e[+-]?\d+)?',s)
arb={s.split('\t')[0]:s.split('\t')[1] for s in Path('results/arm64.tsv').read_text().splitlines() if '\t' in s}
def ball(k):
    return D(arb[k].strip('[]').split()[0])
def group(root,keys,ts):
    assert len(keys.split())==len(ts.split())
    for k,t in zip(keys.split(),ts.split()):
        if t!='_':
            name=root+k
            check(t,ball(name),name)
for i,s in enumerate(['-0.008966 0.016576 0.019450 0.031993 0.038743','-4.26760 7.61791 8.34698 13.729568 23.385065','-4.27065 7.62285 8.35266 13.73891 23.39682','-8.52295 15.21600 16.67119 27.42166 46.72299','-2.13992 3.81886 4.18488 6.88352 11.71609']):
    group(f'S5.{i}.','direct.hat direct.se sigma_aug aug95 project_raw',s)
group('S5.','f4low worstlow 0.direct.chi0 0.environment.hat 1.environment.hat 0.imag.hat 1.imag.hat 0.absolute_PEM_guard','0.039413 0.070734 1742.5652 -0.0101754 -3.41169 0.01322 0.4610 0.09760')
for i,s in enumerate(['-0.11655 0.27206 4.104 0.3310 0.4475 0.4621','-0.08463 0.32370 3.351 0.4478 0.5324 0.5812','-0.11699 0.27286 4.094 0.3318 0.4488 0.4634','-0.08492 0.32488 3.339 0.4495 0.5344 0.5833']):
    group(['Holo.','HoloShift.'][i//2]+str(i%2)+'.','hat se z1 gauss95 floor95 flat_prior95',s)
group('HoloShift.','0.floor95 1.floor95 0.z1 1.z1 2.z1 2.floor95 5.floor95','0.448807 0.534382 4.093712 3.339449 2.56 0.690 1.370')
group('HoloImag.','0.hat 1.hat','-0.00554 -0.0752')
for i,(s,up,lo,hi) in enumerate([('-0.00951187 0.01940093 0.02239981','0.031911688','0.0319116879656','0.0319116879657'),('-0.09125172 0.32463557 0.44272629','0.533978002','0.5339780018552','0.5339780018553')]):
    k=f'S5.{i}.joint.'
    group(k,'hat se gauss95',s)
    v=ball(k+'floor95')
    for t,m in [(up,'above'),(lo,'below'),(hi,'above')]:check(t,v,k+'floor95',m)
    if not i:
        check('0.03191',v,k+'floor95, lower display only','below')
        check('0.03192',v,k+'floor95, safe bound','above')
        check('1.688',(v-D('0.03191'))*10**6,'shortfall in millionths')
    check(['99.49','0.15'][i],D(row('sensitivity','S5 weight fraction',i).split()[-1])*100,'sensitivity, S5 percent')
    for s,t in zip(['PDF native S5 and Holometer multipliers 1 1 ','stored S5 and Holometer multipliers 1 0.5 ','stored S5 and Holometer multipliers 0.5 1 '],[['0.031911687843','0.031972','0.063345'],['0.533977543949','1.065541','0.534281']][i]):
        check(t,row('sensitivity',f'IR {i} '+s).split()[-1],f'sensitivity, IR {i} '+s.strip())
    series(['3.748 4.509 0.8976 2.261','2.949 3.714 1.0688 1.800'][i],nums(row('sky','LOO',i)),f'sky, omissions and PSD convention {i}')
    series(['-0.0160 0.5689 0.93583','-0.0789 0.6549 1.07716'][i],nums(row('sky','PRL sparse',i)),f'sky, sparse fit {i}')
series('0.99988278 0.99997521 1.00016081 1.00075467',nums(row('sky','S5 unfiltered')),'sky, response coherence')
series('0.9981 0.0303 0.0334',nums(row('diagnostics','S5 normalized')),'diagnostics, scatter and lags')
series('0.034645 0.01087 0.01807',nums(row('sky','cal95 ')),'sky, calibration and open left interval')
series('0.01113 0.01808',nums(row('sky','drop [')),'sky, closed left interval')
check('14.620',row('sky','cal95 ',1).split()[1],'sky, calibration IR')
check('0.00081874',row('sky','broad ').split()[-1],'sky, flat calibration')
for x,y in [('0.03','0.03270'),('0.1','0.03446')]:
    check(y,row('diagnostics','S5 AR(1) rho,hat,aug,UF '+x+' ').split()[-1],'diagnostics, AR '+x)
series('-1.29349 -2.38027 3.64142',row('release','460 1000 ').split()[3:],'release, broadband')
for i,s in enumerate(['-0.34 -1.23 5.69','8.56 -1.98 7.03','-26.5 -5.88 9.66','2.76 -3.91 11.3','0.21 -1.41 13.2']):
    series(s,Path('logs/release.log').read_text().splitlines()[i+2].split()[-3:],'release, S5 band '+str(i+1))
series('-0.003318 0.086319 76.733',nums(row('vectors','real '))[2:],'vectors, real')
series('-0.005420 0.094016 88.564',nums(row('vectors','imag '))[2:],'vectors, imaginary')
series('1.0412 7.9840',nums(row('vectors','real '))[:2],'vectors, frequency range')
check('8.08315',row('sky','PDF core real').split()[-1],'sky, outside frame')
check('1.04',D(nums(row('sky','PDF core real'))[0])*10**6,'sky, maximum coordinate change in Hz','above')
check('0.086',nums(row('vectors','real '))[3],'plotted scatter')
for det,values in zip(['H_O4a','L_O4a','H_O4b','L_O4b'],['1.304 1.516 1.615 14.258 15.797 74.084','1.067 1.106 1.151 10.818 11.460 42.162','0.947 1.024 1.112 6.892 7.348 44.944','1.027 1.061 1.120 9.599 10.833 43.231']):
    series(values,nums(row('sky',det+' no '))+nums(row('sky',det+' ir ')),'sky, '+det)
group('H_O4b.','no.sim95.4900 ir.sim95.4900','1.024158 7.348480')
check('0.9468',nums(row('sky','H_O4b no '))[0],'sky, H1 O4b median')
series('0.978076 _ 1.03528 1.04053',nums(row('sensitivity','H_O4b 0 trials')),'sensitivity, trials')
for i,t in enumerate('5.055 2.284 39.046 21.661'.split()):check(t,nums(row('sky','O3 ',i))[0],'sky, O3')
for i,t in enumerate('2.770 2.363 2.718 2.389 2.910 2.701'.split()):check(t,D(row('sky','GQuEST ',i).split()[-1])*10**22,'sky, GQuEST in 1e-22 units')
for i,t in enumerate(['0.117','2.365']):check(t,lines('results/independent.log','Li traced LIGO')[i].split()[-1],'independent, Li trace')
for i,t in enumerate(['0.128','19.95']):check(t,lines('results/independent.log','Jia ')[i].split()[2],'independent, Jia trace')
for i,t in enumerate(['1.628980 0.896934 0.247409','1.790295 0.669032 0.232140']):series(t,nums(row('secondary','local peak',i)),'secondary, peak and integral')
series('5.85 2.61',[D(v)*10**23 for v in nums(row('secondary','peak reference'))],'secondary, approximate strain')
check('8.76',D(row('secondary','QUEST proxy').split()[-1])/10000,'secondary, QUEST proxy')
series('31.927 3.15',nums(row('secondary','QUEST grid 400 ')),'secondary, QUEST design')
check('31.953',row('secondary','QUEST grid 4000 ').split()[3],'secondary, QUEST refinement')
check('2.73570942',D(row('theory','PDS phase budget').split('length budget [')[1].split()[0])*10**14,'theory, squared visibility')
for j,(source,vals) in enumerate([('PDS.','_ 0.000832453 1.13192 1.16738 0.93391'),('PDS30.','0.001484165 0.00165741 2.28330 2.34934 1.87947')]):
    group(source,'f17000000 8to40 narrow17000000_20000 narrow17600000_20000 narrow17600000_25000',vals)
check('6.15007',ball('PDS.f17000000')*10000,'PDS.f17000000, in 1e-4 units')
check('126973',row('theory','root 1 ').split()[2],'theory, unity crossing')
for j,t in enumerate(['2.04407','0.204727','0.00238494']):
    check(t,D(row('theory','Newton hard window',j).split('[')[1].split()[0])/(10**9 if not j else 1),'theory, angular window')
series('0.7424 0.7974 0.8552',lines('logs/vlti.log','')[-2].split()[-3:],'VLTI selected')
check('0.5405',next(s for s in lines('logs/vlti.log','') if 'min median max' in s).split()[-2],'VLTI all')
check('0.2303942216',nums(row('theory','32 D/A'))[0],'theory, finite angular sum')
check('-0.0000375',-D('0.03')**2/24,'signed finite part')
series('8.102701084 5.391246447 2.02493327 1.55919862',[D(a)*10**i for a,i in zip(row('sensitivity','lp tP').split()[-4:],[35,44,46,49])],'sensitivity, constants in stated powers of ten')
check('1.644853627',NormalDist().inv_cdf(.95),'normal inverse')
a=Path('logs/diagnostics.log').read_text().split('8 block means [')[1].split(']')[0]
series('0.51 1.48',[min(map(float,a.split())),max(map(float,a.split()))],'H1 O4a normalized blocks')
check('1.21',D('1.1')**2,'gain squared')
maxdev=max(D(s.split('DC')[0].split()[-1]) for s in lines('logs/power.log','max relative'))
assert maxdev<D('5.55e-11')
bind('5.55','O4 reduction, units 1e-11',maxdev*10**11,'upper allowance')
cite('fixed constants and detector geometry','6.67430 1.054571817 39.06 0.63 0.90')
cite('S5 search and trial calibration','7.7 0.35 0.102 0.103 10.2 10.3')
cite('CSV header and chosen gap','0.00381476 0.0287 0.005')
cite('definitions, examples and plot ticks','0.1 0.2 0.3 0.4 0.5 0.01 0.02 0.03 0.04 0.05 0.06 0.10 0.25 0.50 0.75 0.95')
cite('Li, Bub, PRX and hardware examples','0.6 0.7 2.62 15.6 17.6 3.5')
cite('QUEST publication and Patra thesis','1.83 61.2 6.6')
cite('GRAVITY, ESO and assumed optical budgets','46.6 0.65 0.80 2.2 3.3 5.3')
cite('Lean release prefix','4.37')
for k in '1410.6211 1512.01216 1611.08265 1703.08503 1902.08207 1910.00593 2012.05870 2204.12080 2208.01059 2209.07543 2303.06563 2305.11224 2312.06757 2404.07524 2404.14569 2408.03363 2409.03894 2410.09175 2411.14607 2505.22892 2508.20721 2601.17849 2605.16710 2606.06372 2608.23477 2610.26766 2612.37854'.split():cite('bibliography identifier',k)
print('magnitude\treference\tcomparison\tevidence')
for t,(s,v,m) in sorted(labels.items()):print(t,v,m,s,sep='\t')
