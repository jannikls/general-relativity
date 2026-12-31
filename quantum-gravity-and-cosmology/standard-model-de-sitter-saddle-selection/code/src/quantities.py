"""Independent checks for the reported powers, branch data and decimal table.
Arguments are the path to a Poppler raw text file and the optional token ledger."""
from pathlib import Path
from fractions import Fraction as Q
import csv, re, sys, collections
if not __debug__: raise RuntimeError("Run without -O")
ev=Path(__file__).resolve().parents[1]/'evidence'
intervals={}
with (ev/'intervals.tsv').open() as f:
    for name,l,u in list(csv.reader(f,delimiter='\t'))[1:]:
        assert name not in intervals
        intervals[name]=Q(l),Q(u)
assert len(intervals)==62
def exact(key,rational):
    a,b=intervals[key]
    assert a<=rational<=b,key
def heat(c,v):
    return [106*c/45-87*v/5,c/90-v/30,7*c/360-v/10,-13*c/90-2*v/5]
def power(d,c,v,w,n):
    g,s,f,b=heat(Q(c),Q(v))
    return (d-g-4*s-w*f-n*b)/2
minimal=(45,12)
extended=(48,13)
assert [(power(0,1,0,*m),power(0,0,1,*m)) for m in (minimal,extended)]==[
    (Q(-37,48),Q(161,12)),(Q(-131,180),Q(413,30))]
rows=[('S4',10,2,Q(1),'135/8','779/45'),('Product',6,4,Q(2,3),'319/36','139/15'),
      ('CP2',8,3,Q(3,4),'47/4','1457/120'),('Quotient',4,2,Q(1,3),'355/72','77/15')]
for geom,d,c,v,h,j in rows:
    for content,tag,target in [(minimal,'SMformal',h),(extended,'BL',j)]:
        e=power(d,c,v,*content)
        assert e==Q(target)
        exact(geom+'_'+tag,e)
    assert Q(j)-Q(h)==Q(31,720)*c+Q(7,20)*v
assert power(4,4,0,*extended)==Q(-41,45)
assert power(4,4,0,*minimal)==Q(-13,12)
assert Q('779/45')-Q('135/8')==Q(157,360)
assert Q('319/36')-Q('135/8')==Q(-577,72)
assert Q('139/15')-Q('779/45')==Q(-362,45)
assert heat(Q(2),Q(1))==list(map(Q,('-571/45','-1/90','-11/180','-31/45')))
assert heat(Q(4),Q(2,3))==list(map(Q,('-98/45','1/45','1/90','-38/45')))
assert heat(Q(3),Q(3,4))[::3]==[Q(-359,60),Q('-11/15')]
for k in (1,3,5):exact('pureIndex'+str(k),18*k*k-6)
for k in (1,2,3,7):exact('threshold_over_alpha'+str(k),Q(1,k*k))
exact('D0',Q(64,9)+Q(29,5))
exact('plusCross',Q(75,16))
assert Q(341,200)-Q(75,44)==Q(1,2200)
def fold(u):
    v=1+4*u-u*u
    p=u**4+4*u**3-6*u**2+12*u-3
    return 3*v*p/((3-u*u)**2*(1-u*u))/(9*(2*u/(1+u*u))**2-4)
assert fold(Q(1,2))==Q(75,44)<Q(341,200)<min(fold(Q(2,5)),fold(Q(3,5)))
def triangle(e):return (1-e)/(2-e)
a,b=intervals['epsCLW']
intervals['triangle']=triangle(b),triangle(a)
prefix={'Page_BL':'7.85683171917890684827','nu':'0.28170155790877400592',
        'v':'0.63689657362881486387','foldNu51':'0.50164422786676890679',
        'triangle':'0.33809908732383429846','epsCLW':'0.48919984721451969413',
        'vCLW':'0.56058758822948225731'}
rounded={'foldX51':'1.70441019634797094131',
         'Dprime':'-0.309480686250032074399687994380365',
         'ProductPhys':'11.164540697019006111293570076028272',
         'VW_A51':'-18.208081215375730953129104108478169',
         'flux1_1':'0.40996286','flux1_-1':'1.50464918',
         'slopePlus':'0.02237907','slopeMinus':'0.30145573'}
samples=['0.29101142 0.41565032','0.30092036 0.42151972','0.31142900 0.42756276',
         '0.24557200 1.59256548','0.20124634 1.71869704','0.14198086 1.93089340']
for i,row in enumerate(samples):
    key=('plus' if i<3 else 'minus')+str(i%3+1)
    rounded[key+'_nu'],rounded[key+'_delta']=row.split()
for key,s in {**prefix,**rounded}.items():
    a,b=intervals[key]
    unit=Q(1,10**len(s.split('.')[1]))
    x=Q(s)
    if key in prefix: assert x<=a<=b<x+unit,key
    else: assert x-unit/2<a<=b<x+unit/2,key
print('Exact exponents, heat calibration, flux counts, thresholds and rational fold witness verified')
print(len(prefix),'decimal prefixes and',len(rounded),'rounded results verified against exact endpoints')
if len(sys.argv)>1:
    text=Path(sys.argv[1]).read_text()
    s=re.sub(r'\s+','',text.replace('−','-'))
    body=s.split('[1]G.W.Gibbons')[0]
    for v in [*prefix.values(),*rounded.values()]:
        assert body.count(v)==1,v
    assert collections.Counter(re.findall(r'-?\d+\.\d{6,}',text.split('[1] G. W. Gibbons')[0].replace('−','-')))==collections.Counter([*prefix.values(),*rounded.values()])
    for v in ['eSM=d2-3748χ+16112v','eB-L=d2-131180χ+41330v',
              '(1358,77945)','(31936,13915)','(CP2)=1457120','(gP)=-4145+41330vP',
              '355/72to77/15','-57772','-362/45','581/45','-20/121','75/16','341/200',
              '75/44','1/2200','-18.3118','156,444','3(20-k2)2/256','157/360',
              'Ag-571/45-98/45','As-1/901/45','Aw-11/1801/90','A1-31/45-38/45',
              '7.20×10-45','2.63×10-57','3.13×10-59','4.37.1','3.0.1','3.6.0']:
        assert v in body,v
    for i,x in enumerate(samples):
        assert ['1/4','1/2','3/4'][i%3]+('+' if i<3 else '-')+x.replace(' ','') in body
    if len(sys.argv)>2:
        with open(sys.argv[2]) as f: ledger=list(csv.DictReader(f,delimiter='\t'))
        tokens=[(str(i),v) for i,t in enumerate(text.split('\f'),1) for v in re.findall(r'\d+(?:\.\d+)*',t)]
        assert tokens==[(r['page'],r['token']) for r in ledger]
        print(len(tokens),'numeric tokens in page order match the ledger')
    print('Reported values matched in extracted text')
