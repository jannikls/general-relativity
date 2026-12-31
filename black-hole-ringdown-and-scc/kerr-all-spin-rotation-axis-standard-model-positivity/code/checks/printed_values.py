"""Classify every pdftotext -raw number, including equation and page numbers.
Run checks/rows.sh for the underlying panel proofs. This check is editorial.
"""
import csv, io, re, sys, hashlib
from fractions import Fraction as Q
from pathlib import Path
if not __debug__: raise SystemExit('Verification requires assertions')
def read(p): return Path(p).read_text()
def rows(p): return list(csv.reader(open(p)))[1:]
def nums(s): return re.findall(r'[0-9]+(?:\.[0-9]+)*',s)
def ints(s): return list(map(int,re.findall('[0-9]+',s)))
def txt(x,scale):
    return f'{x//10**scale}.{x%10**scale:0{scale}}'
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw=read(sys.argv[1])
pages=raw.split('\f')
if not pages[-1].strip():pages.pop()
assert len(pages)==33
A=rows('data/cover.csv')
W=rows('data/weyl.csv')
V=rows('data/witness.csv')
assert len(A)==len(V)==65 and len(W)==40
C={}
def add(tag,values):
    for x in values:C[str(x)]=tag
def fixed(tag,s):add(tag,s.split())
# Small integers in algebra also occur as indices, exponents, coordinates and dates.
add('algebra or index',range(0,34))
fixed('spectral mesh and parameters','35 36 37 40 54 80 86 128 224 733 747 0.4732 4.9907 5.0512 0.9603 1.5618 2.8')
fixed('radial and thermal bounds','0.045 0.27 1.27 0.1 0.7 0.9 72 74 35 3.14 2.71828 2.7 3.141592653589794 3.14159265358979323846264338328')
fixed('contour and tail estimates','0.01 0.02 0.025 0.115 0.001 0.020 0.055 0.080 0.133 0.148 0.245 0.325 0.371 0.410 0.440 0.854 0.17 0.20 0.26 0.32 0.35 0.44 0.50 0.52 0.70 0.78 0.85 0.90 0.97 0.99 1.1 1.2 1.4 1.8 1.15 1.30 1.50 2.22 3.3 3.6 4.9 8.99 34 35 40 46 69 130 143 150 156 158 180 200 204 320 432 500 1200 1600 3094 3850 4800 4810 5005 7536 6400 43000 43100 64000 226080 233280')
fixed('figure axis','0.016 0.1 0.2 0.3 0.5 0.75 0.00 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.12 0.15 0.16 0.25 0.32 0.36 0.40 0.44 0.48 0.52')
fixed('software and working precision','4.37.1 3.6.0 3.0.1 0.9.0 256 512 288 224 64')
fixed('spin grid, panel counts and units','37 40 47 48 57 59 60 61 63 64 65 80 100 105 118 130 154 165 200 269 270 557 579 2368 2400 7400 20609 6144 100.000')
fixed('component tables and upper spin chart','155 173 205 384 476 495 565 847 1000 1010 1020 1030 1040 1050 1159 1186 1300 1301 1555 2675 3103 3675 3700 3740 5901 5970 6037 6300 7456 8435 9387 10339 11117 12001 12044 13341 13386 16501 18700 30418 37469 122888 143000 148000 176441 185697 186163 192369 267000 296387 326035 329111 330241 331371 334000 400000 430986 563799 628000 673694 752044 771528 805891 1000000 1030387 1144972 1272998 1833891 4000000 7400000 0.000565 0.001555 0.323210 0.326035 0.000002455')
fixed('production and reconstruction counts','43 44 54 120 136 325 390 469 470 605 40158 44958 71031 0.005314793')
# Quantities derived directly from the signed rows.
low=[]
for i,row in enumerate(A):
    k,l,h,*parts=row
    y,d1,d2,p1,p2,w1,w2,*bounds=map(int,parts)
    assert int(k)==i and Q(l)==Q(i,200) and Q(h)==min(Q(12,37),Q(i+1,200))
    v=[y-d1-d2-p1-p2-n*(w1+w2) for n in range(7)]
    assert [v[n] for n in (0,1,3,5)]==bounds
    assert list(map(int,V[i][6:13]))==[y,d1+d2,p1+p2,w1+w2,v[1],v[3],v[5]]
    if i in (5,63):
        add('binding cell '+str(i),[y,d1+d2,p1+p2,w1+w2,v[0]])
        for key,z in zip('Ydpw',[y,d1+d2,p1+p2,w1+w2]):
            assert f'{key}{i} = {z}' in raw
    low.append(v)
for n in range(7):
    a,i=min((v[n],k) for k,v in enumerate(low))
    assert i==(63 if n<=3 else 5)
    assert f"{n} {str(a).replace('-','−')} {i}" in raw
    add('cell minimum at weight '+str(n),[abs(a),txt(abs(a),9)])
    if n in (1,3,5):
        suffix='n' if n==5 else str(n)
        assert f'SC{suffix} ≥ '+txt(a,9) in raw
assert '−0.000068738' in raw
assert Q(12,37)-Q(165,557)==Q(579,20609)
assert Q(59,200)<Q(165,557)<Q(60,200)
assert Q(12,37)**6*(1+Q(12,37)**2)**3<1
for j,row in enumerate(W):
    a,l,h,u,v,c=row
    assert int(a)==j and Q(l)==Q(64+j,200) and Q(h)==Q(65+j,200)
    x=Q(l)
    assert int(c)==-(-(int(u)+int(v))//(x**3+x**5))
for j in [0,24]:
    b,i=max((int(row[-1]),i) for i,row in enumerate(W) if i>=j)
    assert i==j and b<=[148000000,80000000][j==24]
    add('supplementary ceiling '+str(j),[b])
smallest=min((min(map(int,row[13:19])),i) for i,row in enumerate(V))
assert smallest==(5314395,47)
mixed=[(i,int(row[-1])) for i,row in enumerate(V) if int(row[-1])<0]
assert mixed==[(47,-22912585),(57,-14007480)]
add('witness spare',[smallest[0]]+[abs(x[1]) for x in mixed])
for i,x in mixed:assert '−'+str(abs(x)) in raw
missed=[j for j,s in enumerate(read('logs/arm/512/gain.txt').splitlines()) if s=='fail radius']
assert len(missed)==6 and sum(int(row[3]) for row in V)==9874
add('gain panels',missed+[9874,65*154])
assert all(str(i) in raw for i in missed)
assert len(read('logs/kernel/dependencies.txt').splitlines())==605
assert len(read('lean/changes.psv').splitlines())==44
angular=[ints(r) for r in read('logs/angular.log').splitlines() if 'subcells' in r]
assert [sum(r[j] for r in angular) for j in (1,2,3)]==[4800,44958,40158]
assert 'signed comparisons 470 smallest spare 0 largest 71031 adverse 0' in read('logs/independent.log')
assert 'min slack in nano-units >= 0.005314793' in read('logs/independent.log')
chain=[Q(2*z,1+z*z) for z in map(Q,('6.6','5.88','5.04','4.28','4','3.74','1.04','1'))]
assert chain==[Q(165,557),Q(3675,11117),Q(6300,16501),Q(2675,6037),Q(8,17),Q(18700,37469),Q(1300,1301),1]
t=[ints(s) for s in (read('lean/Extension.lean')+read('lean/Budget.lean')).splitlines() if '⟨⟨' in s]
assert len(t)==270 and t[-1][:2]==[1040,1050]
z=t[-1]
assert z[8]-sum(z[3:7])==z[9]==12001
assert sum(z[10:14])==1186 and sum(z[14:18])==476
for n in (1,3,5):
    m,i=min((r[9]-sum(r[10:14])-n*(min(80000,sum(r[14:18])) if n==5 and r[0]>=3700 else sum(r[14:18])),i) for i,r in enumerate(t))
    assert i==269 and m==12001-1186-476*n
    add('ordinary cell 269',[txt(m,6)])
    assert 'C'+('n' if n==5 else str(n))+' ≥ '+txt(m,6) in raw
assert '12001 −1186 −476n' in raw
assert 'upper five, millionths [12044, 186163, 1144972, 805891, 296387, 8435, 329111]' in read('logs/independent.log')
assert 752044-5*148000==12044 and 752044-5*185697==-176441
assert [1833891-628000-400000,1030387-334000-400000]==[805891,296387]
assert 326035+5901-5*565==329111 and 326035-5*565==323210
assert Q(3103,10**9)-Q(1555,10**6)*Q(1040**2-10**6,4000000)**2>=Q(2455,10**9)
# Text extractors may join adjacent superscripts with their bases.
joined={'101':'10^1','103':'10^3','104':'10^4','106':'10^6','109':'10^9','303':'30^3','1015':'10^15','74002':'7400^2','74005':'7400^5','37002':'3700^2'}
for v,t in joined.items():add('joined '+t,[v])
refs=set(nums(read('references.bib')))
# Cross-check every numeric sequence in the references in citation order.
# Strip URL targets, which do not print. Keep any powers in a title.
blocks=read('references.bib').split('@misc{')[1:]
bib={}
for block in blocks:
    name=block.split(',',1)[0]
    fields='\n'.join(line for line in block.splitlines() if line.strip().startswith(('title =','howpublished =')))
    bib[name]=nums(re.sub(r'\\href\{[^}]*\}', '', fields))
citation_order='two flux axis polar charged rotating reaction twist teuk sc press star maxwell kermions slow fast bosons quant review'.split()
assert len(bib)==len(blocks)==len(citation_order)==19 and set(bib)==set(citation_order)
assert nums(pages[-1])==['33']+[v for j,key in enumerate(citation_order,1) for v in [str(j)]+bib[key]]
# The two new CSV views link printed values to signed losses and chart data.
ordinary=rows('data/ordinary.csv')
signed=rows('data/signed.csv')
assert len(ordinary)==270 and len(signed)==470
assert list(map(int,ordinary[-1][3:]))==[1040,1050,12001,1186,476,476,10339,9387,8435]
assert [i for i,row in enumerate(ordinary) if row[7]!=row[8]]==[0,1,2,3]
assert [len([r for r in signed if r[4]==s]) for s in 'gpw']==[130,130,210]
for j in (9,10):
    assert min(int(r[j]) for r in signed)==0 and max(int(r[j]) for r in signed)==71031
assert [int(r[0]) for r in ordinary if r[9]=='10339' or r[10]=='9387' or r[11]=='8435']==[269]
assert z[3:7]==[1159,24,2,155] and z[8]==13341
assert [326035+5901-565*n for n in (1,3,5)]==[331371,330241,329111]
assert 205+495+847+8==1555 and 384+173+8==565 and 7456-1555==5901
assert all(min(v[n]-(j in (47,57)) for j,v in enumerate(low))==min(v[n] for v in low) for n in (1,3,5))
assert len(missed)+sum(int(row[5]) for row in V)+9874==10010 and missed[0]==154*61
assert sum(int(row[5]) for row in V)==130
assert Q(32,100)+Q(118,100)+Q(36,50)==Q(222,100)
assert len(list(Path('src').rglob('*.cpp')))==12
assert len(list(Path('lean').glob('*.lean')))==43
formal=[len(re.findall(r'^theorem ',read('lean/Pole'+name+'.lean'),re.M)) for name in ['Geometry','Analysis','High','Budget','Table','Union']]
assert formal==[33,23,24,16,0,40] and sum(formal)==136
assert sum(formal)+469==605 and 44+10==54 and 6*65==390 and 20*6==120
# Bind signs, printed contexts and line ordering to the reviewed extraction.
assert digest(sys.argv[1])==read('logs/numbers.log').split('extraction SHA-256 ')[1].split()[0]
fixed('scalar comparison, cited pages','0.862 0.870 0.8')
fixed('date','2026')
doc=io.StringIO()
out=csv.writer(doc,lineterminator='\n')
out.writerow(('ordinal','page','line','token','basis'))
k=0
for p,page in enumerate(pages,1):
    for i,line in enumerate(page.splitlines(),1):
        for m in re.finditer(r'[0-9]+(?:\.[0-9]+)*',line):
            k+=1
            v=m.group()
            code=C.get(v)
            if p==len(pages) and v in refs:code='bibliographic record'
            if line.strip()==str(p):code='pagination'
            if re.search(r'\([IVX]+\.$',line[:m.start()]):code='equation number'
            if not code:raise ValueError((p,line,v))
            out.writerow((k,p,i,v,code))
assert k==len(nums(raw))
if sys.argv[2:]==['--write']:Path('data/numeric-tokens.csv').write_text(doc.getvalue())
assert read('data/numeric-tokens.csv')==doc.getvalue()
print('NUMBERS_OK',k,'tokens on',len(pages),'pages,',len(set(nums(raw))),'distinct strings')
print('extraction SHA-256',digest(sys.argv[1]))
