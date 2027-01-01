"""Read the actual Poppler -raw text, including powers of ten and signed limits."""
from pathlib import Path
import math,re,sys
from fractions import Fraction as Q
from flint import arb as A,ctx
ctx.prec=640
ctx.threads=1
def need(test,*context):
    if not test:raise ValueError(context)
raw=Path(sys.argv[1]).read_text()
def nums(s):return re.findall(r'\d+(?:\.\d+)*',s)
index=Path('evidence/numerals.tsv').read_text().split('reading order\n')[1]
expected=[(int(i),int(j),t.split()) for i,j,t in (s.split('\t') for s in index.splitlines())]
actual=[(i,j,nums(line)) for i,page in enumerate(raw.split('\f'),1)
        for j,line in enumerate(page.split('\n'),1) if nums(line)]
need(actual==expected,'per-line numeral ledger')
print('ALL GROUPS',sum(len(t) for i,j,t in actual),'DIGITS',len(re.findall(r'\d',raw)))
text=re.sub(r'\f\d+\n','\n',raw).replace('−','-')
def after(start,n):
    part=text.split(start)
    need(len(part)==2,start)
    return part[1].strip().splitlines()[:n]
def compact(s):return re.sub(r'\s','',s)
def exact(s):need(compact(s) in compact(text),s)
def log(name):return Path('evidence/'+name+'.log').read_text()
for h in (1,2):
    k=math.prod(range(1,2*h+2,2))
    exact(f'{h} 4/{k*k} {16*2**(2*h)}(Mω){2*h+2}/{k*k}')
print('I: signed absorption multipliers and powers PASS')
rows=after('Position and direction diagT T : T w2 RGR,ext',5)
# Direct double contraction of the rank-four derivative, in a Cartesian basis.
labels=['Pole, axial','Pole, transverse','Equator, radial','Equator, azimuthal','Equator, vertical']
for row,label,(n,e) in zip(rows,labels,[(2,2),(2,0),(0,0),(0,1),(0,2)]):
    diag=[]
    for i in range(3):
        qnn=int(n==e)-Q(1,3)
        qii=int(i==e)-Q(1,3)
        diag.append(((105*(i==n)-15-60*(i==n))*qnn+6*qii)/2)
    norm=sum(a*a for a in diag)
    w2=(diag[0]-diag[1])**2/(2*norm)
    last=w2*8
    pi='0' if not last else str(last.numerator)+'π'+('/'+str(last.denominator) if last.denominator!=1 else '')
    expect=label+' ('+','.join(map(str,diag))+') '+str(norm)+' '+str(w2)+' '+pi
    need(compact(row)==compact(expect),row,expect)
    exact(label+' '+str(w2))
    print('II and figure 2:',expect)
def parse(line):
    return re.sub(r'\s*×\s*10(-\d+)',r'e\1',line).split()
cells={}
def cell(tag,value):
    need(tag not in cells and re.fullmatch(r'\d+(?:\.\d+(?:e-\d+)?)?',value),tag,value)
    cells[tag]=value
rows=after('χ Axial Transverse Radial Azimuthal Vertical',6)
for s,line in zip('0 0.5 0.9 0.99 0.9999 1'.split(),rows):
    spin,*v=parse(line)
    need(len(v)==5 and spin==('1-' if s=='1' else s),line)
    for i,t in enumerate(v):cell(('ratios','10',s,i),t)
radii='6 10 100 1000 100000'.split()
rows=after('r0/M Rvert Rvert/(πϵ2) minRext/(πϵ2)',6)
for rr,line in zip(radii,rows):
    r,y,z,t=parse(line)
    need(r==rr,r,rr)
    tag=('ratios',r,'1',4)
    if tag in cells:need(y==cells[tag],tag)
    else:cell(tag,y)
    cell(('floor',r,0),z)
    cell(('floor',r,1),t)
need(rows[-1]=='Leading limit 0 2.4 1.0770432',rows[-1])
x=Q(3,5)
need((1-x*x)*(24-21*x*x+3*x**4)/10==Q(84144,78125)==Q('1.0770432'),'latitude')
need(Q(9,4)+Q(3,20)==Q(12,5)==Q('2.4'),'equator')
exact('(84144/78125)π = 1.0770432π')
rows=after('Mass example χ Pole axial Equator radial Equator vertical',9)
for j,line in enumerate(rows):
    if j%3==0:
        label=['10 M⊙','Sgr A*','M87*'][j//3]
        need(line.startswith(label),line)
        line=line[len(label):]
    spin,*v=parse(line)
    need(spin==['0','0.9','1-'][j%3] and len(v)==3,line)
    for i,t in zip((0,2,4),v):
        cell(('SI',['10','4000000','6500000000'][j//3],spin.rstrip('-'),i),t)
need(len(cells)==71,'one repeated value',len(cells))
for item in ['1.3271244 ×1020','299792458','0.0072973525643','4.0 ×106','6.5 ×109',
             'IAU 2015 Resolution B3','CODATA 2022','L = 1m','2.51 ×10-39','100000','10-4']:
    exact(item)
print('Adopted SI inputs, masses, scales and exact latitude values PASS')
def check(v,t,tag):
    need(v.is_finite(),tag)
    if t in ('0','1'):
        need(v.contains(int(t)) and abs(v-int(t))<A('1e-25'),tag,t,v)
    else:
        f,_,power=t.partition('e')
        unit=A(10)**(int(power or '0')-len(f.split('.')[1]))
        need(abs(v-A(t))<unit/2,tag,v,t)
def run(rows,name,bits):
    d={}
    lengths={'SI':3,'absolute':3,'ratios':3,'mid':3,'modes':2,'splits':2,'floor':2}
    degree={}
    for line in rows:
        toks=re.findall(r'\[[^\]]+\]|\S+',line)
        f=toks[0]
        if f=='tail':
            r,spin,L,tail=toks[1:]
            degree.setdefault(r,set()).add(int(L))
            if r=='10':need(0<A(tail)<A('2.51e-39'),'tail',tail)
        if f in lengths:
            k=lengths[f]
            for i,tok in enumerate(toks[k:]):
                tag=(*toks[:k],i)
                need(tag not in d,tag)
                d[tag]=A(tok)
    need(len(d)==395 and Counter(t[0] for t in d)==Counter(modes=45,splits=54,mid=56,ratios=70,absolute=70,SI=90,floor=10),'count')
    for tag,t in cells.items():check(d[tag],t,tag)
    # Check the duplicate directly as well.
    check(d['ratios','10','1',4],parse(after('r0/M Rvert Rvert/(πϵ2) minRext/(πϵ2)',2)[1])[1],'repeated radius')
    for i,R in enumerate((Q(12,5),Q(84144,78125))):
        need(abs(d['floor','100000',i]-A(R.numerator)/R.denominator)<A('1e-4'),i)
    need(d['ratios','10','0.9999',4] < d['ratios','10','1',4],'vertical comparison')
    deg=[next(iter(degree[r])) for r in radii]
    need(all(len(v)==1 for v in degree.values()),'cutoff')
    exact('Recurrence, '+bits+' bits '+' '.join(map(str,deg)))
    need('positive intervals 4101/4101 [1/4096,4095/4096]' in rows,'positivity')
    print('III-V: 72 cells PASS',name,bits,'VI: degrees',deg,'quantities',len(d))
from collections import Counter
for name in ['series-a','series-b','series-c']:
    lines=log(name).splitlines()
    for bits in ('256','512'):
        start=lines.pop(0).split()
        need(start[0:2]==['host',name] and start[-2:]==[bits,'1'],start)
        k=lines.index('PASS '+bits)
        run(lines[:k],name,bits)
        lines=lines[k+1:]
    need(not lines,'extra rows')
v=log('verification')
deg={m[1]:int(m[2]) for m in re.finditer(r'^SUM (\d+) \S+ (\d+) tail',v,re.M)}
exact('Independent functions '+' '.join(str(deg[r]) for r in radii))
need(v.count('395 overlap')==15 and v.count('OVERLAP ')==12 and 12*395==4740,'overlap')
need(v.count('PRINTED rounding PASS 72')==2 and v.count(' REJECT ')==45 and v.count(' ACCEPT ')==9,'regression')
need(v.count('[(54, 0), (54, 0)]')==6,'two poles')
for runid in ('a','c'):
    a=log('algebra-'+runid).splitlines()
    groups=[t for t in a if t.startswith('EXACT ')]
    need(len(groups)==34 and sum(int(t.split()[-1]) for t in groups)==109,'algebra')
    need(sum(t.startswith('ZERO ') for t in a)==41 and sum(t.startswith('NONZERO ') for t in a)==5,'zero')
cert=Path('src/Cert.lean').read_text()
names=re.findall(r'^theorem (\S+)',cert,re.M)
lean=log('lean')
need(len(set(names))==len(names)==80 and 'version 4.37.1,' in lean,'kernel')
need(re.findall(r"^'Kerr\.([^']+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",lean,re.M)==names,'axioms')
need(lean.count('⊢ False')==26 and lean.count('REJECTED ')==28 and lean.lower().count('error: type mismatch')==2,'mutations')
for line,(lo,hi) in zip(after('Declarations Mathematical content',5),[(1,25),(26,38),(39,58),(59,73),(74,80)]):
    need(line.startswith(f'{lo}–{hi} '),line)
    print('VII:',lo,hi,names[lo-1],names[hi-1])
for t in ['99 field','196 tensor','10 scaled','90 converted','395 quantities','15 pairings','4740 additional',
          '72 data cells','4101 closed','[1/4096,4095/4096]','4093 intervals','1/32768','52 relative','1 through 54',
          '41 zero','34 groups','109 scalar','Lean 4.37.1','28 valid','28 modified','26 reduce','45 failures']:
    exact(t)
need(4093+8==4101 and Q(4093,4096)+Q(8,32768)==Q(4094,4096),'cell widths')
print('PASS printed values, degree cutoffs, positivity cover and execution counts')
