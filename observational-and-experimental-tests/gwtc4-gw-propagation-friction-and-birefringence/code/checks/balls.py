"""Exact intersections, independent 80-decimal checks and certificate binding."""
from fractions import Fraction as Q
import csv,math,re,collections
from pathlib import Path
import mpmath as mp
mp.mp.dps=80
def check(v,*why):
    if not v:raise ValueError(why)
def csvrows(f):
    with open(f) as stream:return list(csv.reader(stream))[1:]
def parse(f):
    m={}
    for k,t in csvrows(f):
        v,*r=t.strip('[]').split(' +/- ')
        x=Q(v); w=Q(r[0]) if r else 0
        check(0<=w<abs(x)/10**29 and k not in m,k)
        m[k]=x-w,x+w
    check(len(m)==592,f)
    return m
files=sorted(Path('results').glob('*-[25]??.csv'))
check(len(files)==6,files)
data=[parse(f) for f in files]
check(all(t.keys()==data[0].keys() for t in data))
def interval(k,tables):
    a=max(m[k][0] for m in tables);b=min(m[k][1] for m in tables)
    check(a<=b,k,a,b)
    return a,b
bounds={k:interval(k,data) for k in data[0]}
old={k:interval(k,data) for k in data[0]}
check(all(interval(k,data) for k in bounds))
with open('out/common.csv','w') as stream:
    print('key,lower,upper',file=stream)
    for k,(a,b) in bounds.items():print(k,a,b,file=stream,sep=',')
print('592 nonempty exact rational intersections for 6 archived reports;',sum(l==h for l,h in bounds.values()),'singletons')
# Read every arithmetic statement and match its integer operands independently.
cert={}
for line in Path('src/Certificates.lean').read_text().splitlines():
    if line.startswith(('--','namespace','end')): continue
    name,expr=re.fullmatch(r'theorem (\w+) : ([0-9 ^*()≤<∧]+) := by decide',line).groups()
    check(name not in cert)
    cert[name]=expr
check(len(cert)==239)
def verify(key,numbers,ops):
    expr=cert.pop(key.replace('+','plus').replace('-','neg').replace('.','_'))
    check(re.findall('[≤<]',expr)==list(ops) and list(map(int,re.findall('[0-9]+',expr)))==numbers,key,expr,numbers)
def ratio_numbers(k,v):
    a,b=old[k]
    return [a.numerator,v.denominator,v.numerator,a.denominator,v.numerator,b.denominator,b.numerator,v.denominator]
def mm(v):return mp.mpf(v.numerator)/v.denominator if isinstance(v,Q) else mp.mpf(v)
used=set()
def test(k,v):
    check(k not in used,k);used.add(k)
    a,b=bounds[k]
    if a==b: check(abs(mm(a)-mm(v))<=abs(mm(a))*mm('1e-70'),k,v,a)
    else:check(mm(a)<=mm(v)<=mm(b),k,mm(a),v,mm(b))
def scale(k,alpha,mag):
    test(k+'.Aabs',mag)
    n=2*abs(Q(alpha)-2); check(n.denominator==1);n=int(n)
    v=mag if Q(alpha)<2 else 1/mag
    E=mm(mag)**(1/(2-mm(alpha)))
    for label,unit in [('eV',1),('Planck',122*10**26)]:
        slot=k+'.'+label;test(slot,E/unit)
        a,b=old[slot]
        check(a**n<=v**2/unit**n<=b**n)
        l,r=v.numerator,v.denominator
        verify('energy_'+slot,[a.numerator,n,r,2,unit,n,l,2,a.denominator,n,l,2,b.denominator,n,b.numerator,n,r,2,unit,n],'≤≤')
    if k.startswith('G4.') and alpha in ['3','4']:
        photon=({'3':[11*10**19,10**20],'4':[72*10**10,7*10**11]})[alpha][k.endswith('positive')]
        test(k+'.LHAASO_GeV',photon);test(k+'.photon_to_GW',photon*10**9/E)
def rows(name):return csvrows('results/'+name+'.csv')
for alpha,e,x,y,*_ in rows('original3'):
    if alpha=='mg':test('legacy.mg',Q('2.42e-23'));continue
    for side,u in zip(('negative','positive'),(x,y)):scale('legacy.'+alpha+'.'+side,alpha,Q(u)*Q(10)**int(e))
for g,alpha,e,l,h,*_ in rows('updated'):
    key='G'+g+'.'+alpha
    if alpha=='mg':
        mass=Q('2.23e-23' if g=='3' else '1.92e-23')
        test(key,mass);test(key+'.square',mass**2);continue
    a,b=[Q(v)*Q(10)**int(e) for v in (l,h)]
    if a*b>=0:scale(key+'.envelope',alpha,max(abs(a),abs(b)))
    else:
        scale(key+'.positive',alpha,b);scale(key+'.negative',alpha,-a)
for g,alpha,e,y in rows('folded'):scale('fold'+g+'.'+alpha,alpha,Q(y)*Q(10)**int(e))
for k,v in {'mg.improvement':Q(223,192),'PV.Wang.GeV':'.09','PV.WangAmp.GeV':'1e-22','PV.Ng.GeV':'6.8e-21',
            'PV.Ng_over_WangAmp':68,'PV.zeta_low_m':'-6.33e-17','PV.zeta_high_m':'14.27e-17',
            'chiral.low':mp.exp('-.04'),'chiral.high':mp.exp('.04'),'chiral.relative':mp.exp('.08')}.items():test(k,v)
for key,x,y in rows('ssb'):
    test('SSB.'+key+'.m',Q(x)/10**14)
    v=abs(Q(x)-Q(y));verify('ssb_'+key,[v.numerator,200,v.denominator],'<')
test('GW170817.central',Q(438,407))
for label,a,s in [('low',369,1),('high',467,-1)]: test('GW170817.box_'+label,a/(407+s*mp.sqrt(557)))
zlist=['0.01','0.1','0.5','1','1.5']
def xi(b,t,z): return b+(1-b)*(1+mm(z))**(-t)
def cm(c,z):return ((3065+6935/(1+mm(z))**3)/10000)**(-c*10000/(6*6935))
for sample,t,s in [('Pantheon+',144,245),('DESY5',170,266),('Union3',192,285)]:
    a=Q(t,10000);A=a*Q(101,100);n=Q(191,100);p=sample+'.'
    test(p+'lens_floor',mp.sqrt(1+mm(Q(s,100000)))-1)
    test(p+'prior_Xi',mm(a)*mp.log(100)/mm(Q('9.565')*Q('9.9')))
    test(p+'prior_cm',2*a/Q('12.95'))
    test(p+'XiGap_n10',a/20);test(p+'XiDist_n10',a*(1-Q(2,5)**10)/20)
    for m in ('1.91','2.5'):
        k=p+'XiGap_'+m;v=a/2/Q(m);test(k,v);verify('gap_'+k,ratio_numbers(k,v),'≤≤')
    for sg,sign in [('plus',1),('minus',-1)]:
        k=p+sg+'.';b=1+sign*A/(2*n);test(k+'Xi',b)
        for z in zlist:
            test(k+'XiRatio.'+z,xi(mm(b),mm(n),z))
            test(k+'constant.'+z,(1+mm(z))**mm(sign*A/2))
            test(k+'cmRatio.'+z,cm(mm(sign*A),z))
    for label,index,err in [('O5spec','2.7','.075'),('O5photo','2.7','.41'),('ETspectral','1.91','.18'),('ETplusCE','1.91','.06'),('ETbright','2.5','.008'),('LISAreal','2.5','.023'),('LISAopt','2.5','.011')]:
        k=p+label+'.proxy';v=A/(2*Q(index)*Q(err));test(k,v)
        verify('proxy_'+k,ratio_numbers(k,v)+[v.numerator,2,v.denominator],'≤≤<')
        print(k,float(v))
    for label,z,N,err in [('O5','0.1',10,'.1'),('ET','1',1000,'.05'),('CE','1.5',1000,'.05'),('LISA','1.5',30,'.03')]:
        d=mm(A/(2*n))*(-mp.expm1(-mm(n)*mp.log1p(mm(z))))
        rho=mp.sqrt(N*(d/mm(err))**2);num=N*9/rho**2
        test(p+label+'.toy',rho);test(p+label+'.N3_cont',num)
        print(p+label,float(d),float(rho),math.ceil(num))
    print(sample,'shift percent z=.01',mp.nstr(100*(xi(1+mm(A/(2*n)),mm(n),'.01')-1),16))
for g,s,v,_ in csvrows('out/fractions.csv'):
    v=Q(v);k=g+'.below.'+s;test(k,v)
    verify('cut_'+k,ratio_numbers(k,v)+[v.numerator,1000,v.denominator,11],'≤≤<')
for group in ('cm','wide','spectral','narrow'):
    for z in zlist:
        for sign in ('plus','minus'):
            r=old['Union3.'+sign+('.cmRatio.' if group=='cm' else '.XiRatio.')+z]
            k=group+'.R'+z
            l=old[k+'.500'][1];h=old[k+'.9500'][0]
            check(l<r[0] and r[1]<h)
            def cross(x,y):return [x.numerator,y.denominator,y.numerator,x.denominator]
            verify('contain_'+k+'_'+sign,cross(l,r[0])+cross(r[1],h),'<<')
check(not cert,cert)
print('239/239 certificate operand and comparison checks')
probs=[500,1585,5000,8415,9500]
xy=[[mm(t) for t in line.split()] for line in Path('results/bright.txt').read_text().splitlines()]
areas=[mp.mpf(0)]
for (u,p),(v,q) in zip(xy,xy[1:]):areas.append(areas[-1]+(v-u)*(p+q))
for level in probs:
    target=areas[-1]*level/10000
    i=next(i for i,s in enumerate(areas) if s>=target)
    test('GW170817.H0.'+str(level),xy[i-1][0]+(xy[i][0]-xy[i-1][0])*(target-areas[i-1])/(areas[i]-areas[i-1]))
# Re-evaluate the exact decimal input behind each proposed quantile using high precision.
pools=collections.defaultdict(list)
for row in Path('results/draws.txt').read_text().splitlines():
    g,pipe,b,t=row.split();pools[g].append((pipe,b,t))
for g,draws in pools.items():
    counts=collections.Counter(p for p,_,_ in draws)
    variables=(['cM'] if g=='cm' else ['Xi0','n'])+['abs_alpha0']+['R'+z for z in zlist]
    for k in variables:
        def transform(u,t,convert):
            if k.startswith('R'):
                z=convert(k[1:])
                if g=='cm':return ((3065+6935/(1+z)**3)/10000)**(-u*10000/(6*6935))
                return u+(1-u)*(1+z)**(-t)
            if k=='abs_alpha0':return abs(u if g=='cm' else 2*t*(u-1))
            return t if k=='n' else u
        order=sorted(draws,key=lambda row:transform(float(row[1]),float(row[2]),float))
        j=0;total=Q(0)
        for prob in probs:
            while total<Q(prob,10000):
                name,b,t=order[j];total+=Q(1,2*counts[name]);j+=1
            test(g+'.'+k+'.'+str(prob),transform(mm(b),mm(t),mm))
check(used==bounds.keys(),bounds.keys()-used)
print(len(used),'independent numerical evaluations agree at reported precision')
