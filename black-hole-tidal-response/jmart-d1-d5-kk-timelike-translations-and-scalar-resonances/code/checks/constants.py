"""Additional arithmetic and numerical checks for quoted bounds outside the tables."""
if not __debug__: raise SystemExit("Certification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as Q
import csv,json,re
from flint import arb as R, acb as C, ctx
from roots import proof
ctx.threads=1
def lines(f):return Path(f).read_text().splitlines()
def values(s):return [R(t) for t in re.findall(r'\[[^\]]+\]',s)]
def rounded(x,mid,eps):
    assert abs(x-R(mid))<R(eps),(x,mid,eps)
    print(mid,eps,x.str(30))
spec=list(map(json.loads,lines('logs/setC-512.jsonl')[1:]))
kerr=spec[16]
assert (kerr['case'],kerr['l'],kerr['m'])==('Kerr',2,0)
for bits in [256,512]:
    ctx.prec=bits
    print('Kerr check at archived decimal center',bits)
    proof(C(*kerr['z']),C(*kerr['L']),2,0,True)
for row in spec:
    for i,s in enumerate(row['z']+row['L']):
        if row['case']=='Schw' and i==3:
            assert s=='0'
            continue
        assert len(s.split('e')[0].replace('-','').replace('.','').lstrip('0'))==65
assert len(spec)==20
err=R(0,R(2)**-64)
def time(row):return -1/(R(row['z'][1])+err)
assert time(spec[10])>time(spec[6])
rounded(time(spec[6]),'3029.22','.005')
n=0
for f in sorted(Path('logs').glob('*.infinite')):
    rows=lines(f)[2:-1]
    assert len(rows)==14
    for line in rows:
        a=values(line)
        assert a[2]<R('.782') and a[-2]<R('.0000584') and a[-1]<R('.000234')
        n+=1
assert n==84
independent=[values(s) for s in lines('evidence/roots-full.log') if re.match(r'^\d -?\d \[',s)]
assert len(independent)==30
for a in independent[:28]:
    assert a[0]<R('.647') and a[-2]<R('.000041') and a[-1]<R('.000164')
for a in independent[28:]:
    assert a[0]<R('.097') and a[-2]<R('.00000164') and a[-1]<R('.00000654')
print('PASS infinite constants and angular and radial label counts')
fam=list(csv.DictReader(open('data/family.csv')))
assert len(fam)==1162
bad=[i for i,row in enumerate(fam,1) if (int(row['exact_sign'])==1)!=(float(row['grid_max'])<0)]
assert bad==[1062] and sum(float(x['grid_max'])<0 for x in fam)==582
assert sum(x['exact_sign']=='1' for x in fam)==581 and sum(x['exact_sign']=='-1' for x in fam)==581
row=fam[1061]
assert row['n']=='6' and row['exact_sign']=='-1'
p,a,b=[R(float.fromhex(row[k])) for k in ('p.hex','s1sq.hex','s5sq.hex')]
q=(p+1)*35/(p-35)
s=(a*b).sqrt()
w=(p+1).sqrt()/(6*((1+a)*(1+b)).sqrt()+s)
u=max(0,((p-35)/(36*p)).sqrt()*(q*s*w/(p+1).sqrt()-1))
rounded(1-w*w-u*u,'-.0001414725754626678','5e-20')
rounded(R(row['grid_max']),'-9.37768e-6','5e-12')
assert Q(152303955,10**9)**2+Q(988420215,10**9)**2>Q('1.000171')
assert 1+100+1443-4-320==1220 and 3900*2==7800 and 3900*4==15600
assert Q(32,121)**2/40960==Q(10,2420**2) and Q(72,121)**2/103680==Q(5,1210**2)
assert (10+390+90+1170,54*Q(2,3)*Q(10,3))==(1660,120)
assert 1780-25**2-3==1152 and Q(1780,625)==Q(356,125)==Q('2.848')
assert Q(5,96)*Q(2*1780+1152,625)==Q(89,300)+Q(12,125)==Q(589,1500)
assert 6*Q(589,1500)==Q(589,250)==Q('2.356')
assert -4*Q(589,1500)/7==-Q(589,2625)
assert 100-Q(80**2,25)==-156 and Q(868,25)/(-Q(156,25))==-Q(217,39)
assert (-Q(135408,625)-Q(156,25)**2)/25**4==-Q(159744,244140625)
assert Q(2677,96)*Q(3089529,21416)==Q(1029843,256)
print('PASS exact specializations and printed transformations')
assert R('.4')**R('-2.14')>5 and Q(5)/Q('.4')**2==Q('31.25')
assert 111*Q('.3')==Q('33.3') and Q('1.15')**2<4*Q('.7')*Q('.5')
assert Q(4620,756)==Q(55,9) and Q(5460,756)==Q(65,9)
assert Q(679280,2268)==Q(24260,81) and Q(85680,2268)==Q(340,9) and Q(35280,2268)==Q(140,9)
print('PASS reduced phase coefficients and noise lower bounds')
ff=list(csv.DictReader(open('data/continuous.csv')))
emri,=[r for r in ff if r['m2']=='10.0' and r['term']=='heat']
rounded(R(emri['SNR2_arb']),'1.49','.005')
rounded(R(emri['SNR6_arb']),'6233','.5')
assert len(ff)==90
for f in Path('logs').glob('*.fisher'):
    grid=Path(str(f).replace('.fisher','-PN.jsonl'))
    for a,b in zip(lines(f)[1:],lines(grid)[1:],strict=True):
        x,y=json.loads(a)['fisher'],json.loads(b)['fisher']
        assert len(x)==len(y)==10
        for key in x:
            for v,w in zip(x[key],y[key][1:],strict=True):
                assert abs(R(v)/R(w)-1)<R('6.02e-6')
assert len(lines('evidence/optimizer.log'))==72
assert len([x for x in lines('evidence/public.log') if ' exit 1 ' in x])==72
assert len([x for x in lines('evidence/public.log') if x.endswith(' refused')])==30
print('PASS continuous projections, optimizer and refusal counts')
