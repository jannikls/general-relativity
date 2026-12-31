"""Reconcile pdftotext -raw output, with all numbers indexed by page and position.
Usage in the certificate root: python3 check_print.py raw.txt manuscript.bbl > print.tsv
"""
if not __debug__:
    raise SystemExit("Run without Python optimization")
from pathlib import Path
from fractions import Fraction as Q
import re,sys,csv,math
from collections import Counter
from flint import arb as A,ctx
ctx.prec=256
def read(p):return Path(p).read_text(encoding="utf-8")
def require(ok,where):
    if not ok: raise ArithmeticError(where)
def tokens(t):return re.findall(r"\d+(?:\.\d+)*",t.replace("²"," 2 "))
def balls(t):
    return [(Q(m)-Q(r),Q(m)+Q(r)) for m,r in re.findall(r"\[([^ \]]+) \+/- ([^ \]]+)\]",t)]
def fixed(n,p):return str(n//10**p)+'.'+str(n%10**p).zfill(p)
raw=read(sys.argv[1])
pages=raw.rstrip("\f").split("\f")
require(all(p.split()[0]==str(i) for i,p in enumerate(pages,1) if i!=1),"page sequence")
allnums=Counter(tokens(raw))
# Every table token, including column order and rounding direction.
rows=list(csv.reader(read("data/all.csv").splitlines()))
require(len(rows)==17 and len(rows[0])==14,"six runs")
gain=balls(read("receipts/angular.log"))
loss=balls(read("receipts/heat.log"))
require(len(gain)==len(loss)==16,"independent records")
lean=read("lean/Certificate.lean")
expected=[];prices=[]
for i,row in enumerate(rows[1:],1):
    l,h,*pairs=map(int,row)
    require(len(pairs)==12 and len(set(pairs[0::2]))==len(set(pairs[1::2]))==1,row)
    g,d=pairs[:2]
    require(f"⟨{l}, {h}, {g}, {d}⟩" in lean,row)
    n=909*(968*g-1000*d)
    prices.append(n)
    v=math.floor(gain[i-1][0]*10**8)
    w=math.ceil(loss[i-1][1]*10**8)
    require(v>=1000*g and w<=1000*d,(i,v,w))
    expected.append(' '.join(map(str,[i,l,h,g,d,fixed(n,11),fixed(v,8),fixed(w,8)])))
require('\n'.join(expected) in raw,"ordered table")
require(prices.index(min(prices))==0 and prices[1:].index(min(prices[1:]))==14,"minimizers")
require(rows[2][0]=="2000" and rows[16][1]=="50000","real endpoints")
# Recheck quantitative conclusions and independent enclosures.
for i in [0,15]:
    require(str(prices[i]) in read("lean/Unified.lean") and allnums[fixed(prices[i],11)]>=4,"minimum")
for host in ('alpha','beta','gamma'):
    for p in (256,512):
        ext=balls(read(f"logs/{host}/exterior{p}.log"))
        require(len(ext)==7 and ext[1][0]>Q('1.97') and ext[-1][0]>Q('.98792242'),"direct")
        for (_,v),b in zip(ext[2:6],['.001965868','.7201697','.004646231','.006062']):
            require(v<Q(b),b)
b=balls(read("receipts/reciprocal.log"))
require(len(b)==9 and b[5][0]>Q('1.99987') and b[8][0]>Q('.98958032'),"reciprocal")
for i,v in [(3,'.000821256'),(4,'.707240'),(6,'.004642783'),(7,'.005223607')]:
    require(b[i][1]<Q(v),v)
require((1-2*Q('.006062'))*36864/36865>Q('.9878')>Q('.968'),"tangent")
require(Q('.013296')/1000==Q('.000013296')>Q('.000013295'),"global")
require(Q('1.562411')/8000>Q('.000013295') and Q(1980,9901)<Q(1,5)<Q(1580,6341),"join")
require(Q(31,32)**3>Q('.909') and Q(401,400)**3<Q('1.005')**2,"weights")
require(Q('.0127')>Q('.0126')*Q('1.005') and Q('.0126')*8000==Q('100.8'),"scale")
require(abs(100*(1-(A(1)/4).cos())-A("3.10876"))<A(".000005"),"solid angle")
require(abs(600*(A(1)/4).sin()**2-A("36.7"))<A(".05"),"moving offset")
lin=read("receipts/linear.log").splitlines()
require(len(lin)==34 and sum(t.endswith("sentinel") for t in lin)==12 and sum(t.endswith("PASS") for t in lin)==21,"linear")
for key,x,y in [('d 1075','-0.01045417','-0.02523654'),('gain 1073','2.955264','2.723712')]:
    rec=balls(next(t for t in lin if t.startswith(key+' 2 ')))
    for (lo,hi),z in zip(rec,(x,y)):
        require(max(abs(lo-Q(z)),abs(hi-Q(z)))<Q(1,2*10**len(z.split('.')[1])),z)
for p in (256,512):
    vals=[]
    for base in ["data","unshared"]:
        vals.append([Q(t.split()[1]) for t in read(f"{base}/gain{p}.txt").splitlines()])
    require(len(vals[0])==len(vals[1])==1282,p)
    diff=[abs(x-y) for x,y in zip(*vals)]
    require(sum(d>0 for d in diff)==339 and max(diff)==Q(1,10**14),"prices")
    for tag,n in [('d',2640),('x',880)]:
        prices0=read(f'data/{tag}{p}.txt').splitlines()
        require(len(prices0)==n and sum(Q(t.split()[1])<=-9 for t in prices0)==(10 if tag=='d' else 176),tag)
formal=read("receipts/formal/new.log")
require(len(re.findall("^PASS ",read("receipts/formal/base.log"),re.M))==28,"modules")
require(formal.count("does not depend on any axioms")==5 and formal.count("depends on axioms: [propext, Classical.choice, Quot.sound]")==117,"dependencies")
require("52 of 52 local rejections" in read("receipts/formal/mut.log") and "10 independent local rejections" in read("receipts/formal/probes.log"),"mutations")
for n,k in zip(['Analytic','Exterior','Budget','Certificate','Unified'],[52,20,19,17,14]):
    require(len(re.findall('^theorem ',read('lean/'+n+'.lean'),re.M))==k and f'{n} {k}' in raw,n)
require("Total 122" in raw and '4.37.1' in formal,"formal total")
for x in ['0.013296','0.000013295','0.968','0.9878','0.98792242','0.98958032','3.10876','339','122']:
    require(allnums[x]>0,x)
# A separate numerical sequence for the bibliography, including all references.
bbl=re.sub(r'\\href\{[^}]+\}',"",read(sys.argv[2]))
bbl=bbl.split(r'\bibitem')[1:]
require(len(bbl)==21,"bibliography")
refs=[]
for i,entry in enumerate(bbl,1):refs.extend([str(i)]+tokens(entry))
bibstart=raw.index('[1] S. A. Teukolsky')
bib=raw[bibstart:]
require(tokens(re.sub(r'\f\d+\n','\n',bib))==refs,"bibliographic numbers")
# Explicit analytical inputs and normalizations. These check transcription,
# separate from the computed results above.
catalog={}
def add(label,entries):
    for value in entries.split():catalog[value]=label
add("power of ten (flattened)",'103 105 106 109 1011 1012')
add("plot scale",'0.02 0.04 0.06 0.08 0.10 0.12 0.14 0.96 0.97 0.98 0.99')
add("literature locator",'1973 1974 1.1 10.1 4.9 4.12 4.30 4.44 5.8')
add("units and formula",'100 1000 239 400 401 500 8000 909 968 909000 36864 36865 1.005 0.909')
add("trial and projection",'0.001 0.6 0.036 0.2775 1.37 2.01 2.8 0.4732 0.1183 320 3936 7680 17871')
add("radial inputs",'0.1 0.15 1.01 0.0025 0.012 0.0145 0.05 0.3 1.5 2.34 1024 1040 1200 3072 4096 8192')
add("contour and tariffs",'0.00251 0.01 0.017 0.04 0.075 0.109 0.2 0.24 0.244675 0.371 0.39 0.44 0.54 0.65 0.78 0.82 0.93 0.998 1.2 1.75 3.3 6.6 7.50125 15.70125 20.5 63.84 127 170 252 600 1500 2000 3000 3094 113040')
add("heat and tails",'0.0064 0.081 0.16 0.4 0.5 0.51 0.75 0.85 1.21 2.525 2.53 4.5 151 188 200 480 960')
add("upper panels",'0.60 0.039423 0.024698 0.021288 4.063772 7.9 9.9 150 270 333 650 670 1300 1301 1580 1980 6341 9901 12821042 11081199 177421 1562411')
add("run parameters and counts",'117 122 176 179 256 288 339 384 512 704 880 1282 2640 4.37.1')
add("point enclosure",'0.01045417 0.02523654 2.955264 2.723712 1073 1075')
add("geometry check",'3.10876 36.7')
add("exterior result",'0.968 0.9878 0.98792242 0.98958032 1.97 1.99987 0.000821256 0.001965868 0.004642783 0.004646231 0.005223607 0.006062 0.707240 0.7201697')
add("theorem or join",'0.000013295 0.000013296 0.0126 0.0127 0.013296 1.562411 100.8 2255039928 4626351864 0.02255039928 0.04626351864')
part=raw[:bibstart]
print("page\tordinal\ttoken\tbasis")
serial=0
for page,content in enumerate(pages,1):
    for line in content.split('\n'):
        vals=tokens(line)
        for i,v in enumerate(vals):
            if page>1 and i==0 and line==content.split('\n')[0] and v==str(page):kind="page"
            elif line in expected:kind="ordered certificate row"
            elif line not in part and line in bib:kind="bibliography"
            elif v=='2026' and 'Dated' in line:kind="date"
            elif v in catalog:kind=catalog[v]
            elif v in ('7569','4846'):kind="first row"
            elif v.isdigit() and int(v)<100:kind="formula, index or count"
            else:raise ValueError((page,v,line))
            serial+=1
            print(page,serial,v,kind,sep='\t')
require(serial==sum(allnums.values()),"completeness")
print(f"{serial}/{serial} numeric tokens across {len(pages)} pages, {len(allnums)} distinct. 16 rows, 96 pairs, 21 references.",file=sys.stderr)
