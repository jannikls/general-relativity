"""Check Poppler raw text. Without a file argument, verify the archived token ledger.
The column named source identifies a numerical witness, a calculation, or a class
of non-certificate numerals. Power joins are specific to raw PDF extraction.
"""
import csv,re,sys
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
from records import balls,load,lines
if not __debug__: raise SystemExit('Enable Python assertions')
pattern=re.compile(r'[0-9]+(?:\.[0-9]+)?')
def read(name):return Path(name).read_text()
def nums(s):return pattern.findall(s)
rowmark={}
catalog={}
def register(tag,s):
    for k in nums(s):catalog.setdefault(k,tag)
def witness(tag,row):
    key=' '.join(map(str,row)).replace('−','-')
    assert key not in rowmark
    rowmark[key]=tag
    for v in key.split():
        if v.startswith('-'):v=v[1:]
        if v.isdigit() and int(v)<34:continue
        if pattern.fullmatch(v):catalog.setdefault(v,tag)
def table(f):
    return sorted([list(map(int,nums(line))) for line in read('lean/'+f+'.lean').splitlines() if re.match('  ⟨[0-9]',line)][:8])
def fixed(n,p=6):
    v=Q(n)*10**p
    assert v.denominator==1
    w=abs(v.numerator)
    return ('-' if v<0 else '')+str(w//10**p)+'.'+str(w%10**p).zfill(p)
def fmt(n,p=6):return fixed(Q(n,10**p),p)
def chart(z):return 2*z/(1+z*z)
opt=table('Bridge')
for r in opt:
    assert r[2]-sum(r[3:7])==r[7]
    witness('I_Bridge',r)
assert len(opt)==8
pairs=re.findall(r'\((\d+),(\d+)\)',read('src/groups.py').split('if M<=i')[0])
assert len(pairs)==16
for i in range(0,16,4):
    witness('II_groups',['Last','M']+[a for a,b in pairs[i:i+4]])
    witness('II_groups',['Count']+[b for a,b in pairs[i:i+4]])
cells=[list(map(int,r.split()[1:])) for r in lines(load('tables'),'cell ')]
assert len(cells)==27
for r in cells:witness('III_closure',r)
cover=list(csv.reader(read('predecessor/data/cover.csv').splitlines()))[1:]
assert len(cover)==274
for r in cover[270:]:witness('IV_cap',[r[k] for k in (3,7,8,10,14,15,16)])
spin=read('lean/SmallSpin.lean')
fields=['Optical','Maxwell','Weyl']
for name,r in zip(fields,lines(spin,'  grav : ∀')+lines(spin,'  photon : ∀')+lines(spin,'  weyl : ∀'),strict=True):
    witness('V_window',[name]+nums(r)[-2:])

landau=[]
for field,r in zip(['2','1','1/2'],spin.split('structure Landau')[1].split('variable')[0].splitlines()[1:4],strict=True):
    bounds=[int(sign+d) for sign,d in re.findall(r'(-?)0\.(\d{9})',r)]
    assert len(bounds)==2
    witness('VI_ladder',[field,*bounds])
    landau.append(bounds[0])
batches=Counter()
for r in load('batches').splitlines():batches[r.split()[0]]+=int(r.split()[4])
for name,k in [('Long direct replacements','core'),('Corrective direct rows','fix'),('Other direct rows','direct'),
               ('Grouped rows','group'),('Additional grouped rows','extra'),('Vertical rows','vertical')]:
    witness('VII_tasks',[name,batches[k]//(2 if k=='vertical' else 1)])
for name,plan in [('First','gain'),('Second','credit')]:
    witness('VII_tasks',[name,'gain bands',len(read('data/'+plan+'.txt').splitlines())])
for j,label in [(1,'1/2'),(2,'1'),(4,'2')]:
    omega=Q(32*j-15,32)
    r,=[s for s in lines(load('scattering'),f'J {j} M {j} z 4.00000 ') if balls(s)[0][0]<=omega<=balls(s)[0][1]]
    vals=[fmt(round((a+b)*500000)) for a,b in (balls(r)[-4],balls(r)[-1])]
    witness('VIII_scattering',[label,fixed(omega,5),*vals])
assert len(rowmark)==64
bridge=read('lean/Bridge.lean')
frac=[chart(Q(x,1000)) for x in [4800,4280,4000,3740,1050,1040]]
assert [str(x) for x in frac]==['240/601','2675/6037','8/17','18700/37469','840/841','1300/1301']
length=1-frac[1]
register('chart',' '.join(map(str,frac+[length]))+' '+fmt(round(length*10000),2))
for n in (1,3):
    floors=[]
    for first,p,w in [(0,334,143),(4,628,267)]:
        g=min(r[7] for r in opt[first:first+4])
        loss=p+w*n
        v=fmt(g-loss*1000)
        assert v in bridge
        floors.append(v)
        register('Bridge',' '.join([fmt(g),fmt(p,3),fmt(w,3),fmt(loss,3),v]))
    joint=min(int(r[15+(n==3)]) for r in cover)
    assert fmt(joint) in bridge
    register('cover',str(joint)+' '+fmt(joint))
    scaled=min(int(r[8])+int(r[13]) for r in cover[270:])
    res=min(int(r[7])-int(r[11])-n*int(r[12]) for r in cover[270:])
    register('scaled_cap',fmt(scaled,9)+' '+fmt(res))
    low=landau[0]+landau[1]+n*landau[2]
    after=10*low-(2+n)
    window=608454+34282+n*933
    assert all(v in spin for v in [fmt(low,9),fmt(after//10,9),fmt(window,8)])
    register('SmallSpin',' '.join([fmt(low,9),fmt(after,10),fmt(after//10,9),fmt(window,8)]))
g=min(r[7] for r in table('LowerSpin'))
assert '1.191' in bridge
register('open_budget',fmt(g)+' 1.191 '+fmt(g-1191000))
register('cover',' '.join(cover[269][7:])+' 270 273 274 3730 3720 1000 2000')
register('cap_components','205 495 847 1555 384 173 565 3103 1.04 0.340 0.460')
assert 205+495+847+8==1555 and 384+173+8==565
for i in [0,4]:register('optical_losses',str(sum(opt[i][3:7])))
angles=load('tables')
for name in ['sector','credit']:
    a=[int(s.split()[3]) for s in lines(angles,'angle '+name+' ')]
    register('angular_minimum',fmt(min(a)))
wide=min(int(s.split()[6]) for s in lines(angles,'angle sector '))
register('wide_plan',fmt(wide//1000*1000-sum(opt[4][3:7])))
r=read('data/closure.txt').splitlines()[-1].split()
register('closure_example',' '.join(r)+ ' '+str(sum(map(int,r[2:5]))))
for i in [1,2]:register('closure_example',fmt(cells[-1][i],9))
assert min((143 if a<4000 else 267)*10**6-w for a,w,*_ in cells)>142620
assert min((334 if a<4000 else 628)*10**6-p for a,w,p,*_ in cells)>142620
register('batch_comparison','234 4.907 0.00014262')
register('diagnostic_bounds','1.312 2.28 2.43 2.86 1.57 1536 1300 96 120 60')
register('profile_errors','1.183 3.641 2.70 3.81 91015740601081815040')
register('relaxed_exterior','4.695')
a,b=balls(lines(load('levels'),'level 4 -3 ')[0])[0]
register('lowest_ladder',fmt(round((a+b)*10**11/2),11))
register('formal_and_precision','43 24 19 18 17 4.37 3.0 3.6 256 512 320 64')
register('axis_ticks','0.5 1.5 3.74 3.80 3.90 4.00 4.10 4.20 4.28 187 188 189 190 191')
# Explicit numerical parameters, units and analytical constants outside the data tables.
register('field_cells',str(len(cells)*2))
register('finite_mesh','112 128 192 384 548 549 708 4000 4001 4002 40 480 1.70 2.90 3.98 4.26')
register('thermal_and_tail','0.09 0.045 0.123 2.14 4.34 2.2 0.90 1.7 1.005 100 5.8 1002000 200 3300 0.306 0.47 0.235 1.88 0.14 1001 0.214 0.021')
register('Hermite_and_ellipse','45 49 68 70 1.55 0.95 2.4 3.2 144 148 0.001 0.148 0.6 0.4 0.625 2.9 5.52 1.6 13.2 0.76 11.6 50 1.06875 1.38125 0.09375 1.39 0.1 147 0.005')
register('spectral_estimate','4.2 0.7 3000 216 160 80 78 100000 0.15 96900 0.004 2.40 0.70 0.25 500 262')
register('ladder_nodes','150 218 110 232 32768')
register('reversal_identity','36 48')
register('flattened_power','100 106 107 109 1010 1011 1012 1013 1015 1023 10156 2164 5006 7006 327683 0.2962 1.62 101110131023')
register('date','2026')
small=set(map(str,range(34)))
bib=set(nums(read('records/references.bib')))|set(map(str,range(1,22)))
ledger=Path('records/numbers.tsv')
def context(p,v):
    # A few numerals recur with different meanings in different parts of the paper.
    if p<15 and v in ('60','120','191','192','384','66','126'):return 'angular_panels'
    if p==3 and v=='0.1':return 'literature_Fig12'
    if v in ('3.74','4.28') and p!=9:return 'finite_mesh'
    if v in ('0.5','1.5','64','0.4','0.001','200') and 25<=p<=27:return 'spectral_estimate'
    if p==11 and v=='384':return 'finite_mesh'
    if p in (12,14,15,17) and v in ('60','120','128','192','240','1000','2000'):return 'finite_mesh'
    if p in (23,24) and v in ('60','96','191','200','512','100'):return 'Hermite_and_ellipse'
    if p in (26,27) and v=='1010':return 'flattened_power'
    if p==28 and v=='1.6':return 'ladder_error'
    if p in (27,28) and v in ('128','43','216','32768'):return 'ladder_nodes'
    if p>=31 and v in ('40','1300','144','96','60','120'):return 'diagnostic_bounds'
    if p==17 and v in ('1000','2000','240'):return 'finite_mesh'
    if p==28 and v=='100':return 'flattened_power'
    if p==24 and v=='100':return 'Hermite_and_ellipse'
    if p==29 and v=='1000':return 'formal_witness'
    return catalog.get(v)
def extract(path):
    raw=Path(path).read_text()
    pages=raw.rstrip('\f').split('\f')
    assert len(pages)==33
    flat=' '.join(raw.replace('−','-').split())
    for test in ['I = [2675/6037,18700/37469]', 'J∗ = [18700/37469,1), K∗ = [1300/1301,1)',
                 'C1 ≥ 0.553387, C3 ≥ 0.267387', 'C1 ≥ 0.010339, C3 ≥ 0.009387',
                 'C1 ≥ 0.000111411 +0.007572κ2', 'C3 ≥ 0.000111411 +0.006442κ2',
                 '1 - 2675/6037 = 3362/6037','55.69%', 'negative for ξ ≥ 10156',
                 'F1(ξ) > 0.194200872', 'F3(ξ) > 0.193525004', '11/10 ≤ y ≤ 27/20, -3/2 ≤ α ≤ -1',
                 '1/2 ≥ 0.00643669','1/2 ≥ 0.00645535','0.1942008727, 0.1935250045',
                 'P ≥ -0.334','W ≥ -0.143','P ≥ -0.628','W ≥ -0.267','[π/192,π/128]',
                 '0.938891','0.404891','3.641 ·10-11','0.194200872 and 0.193525004',
                 '0.553387 and 0.267387','0.010339 and 0.009387','-0.70,-0.25',
                 '153666769200, 74635328346, 33960913037','361407444104, 111169960754, 152988466096',
                 '0.194200873 and 0.193525005','0.266857372','0.627691785','-1555/106','-565/106','0.00014262','1.312 ·10-22','2.28 ·10-13','2.43 ·10-23']:
        assert test in flat,test
    seen=Counter()
    result=['page\tline\tcolumn\ttoken\tsource']
    back=False
    errors=[]
    for p,page in enumerate(pages,1):
        for i,line in enumerate(page.splitlines(),1):
            key=' '.join(line.replace('−','-').split())
            if key in rowmark:seen[key]+=1
            if line.startswith('[1] S. Hollands'):back=True
            for m in pattern.finditer(line):
                v=m[0]
                if key in rowmark:tag=rowmark[key]
                elif i==1 and p>1 and v==str(p) and key==v:tag='pagination'
                elif back:tag='bibliography' if v in bib else None
                elif line[m.end():].startswith(']') and v in small and int(v)<=21:tag='reference_or_index'
                elif re.search(r'\([IVXA]+[.]$',line[:m.start()]) and v in small:tag='equation'
                elif v in small:tag='small_integer_or_index'
                else:tag=context(p,v)
                if tag is None:errors.append((p,i,v,line))
                result.append(f'{p}\t{i}\t{m.start()+1}\t{v}\t{tag}')
    assert seen==Counter({k:1 for k in rowmark}),set(rowmark)-set(seen)
    assert not errors,errors
    assert len(result)==1+len(nums(raw))
    return '\n'.join(result)+'\n'
if len(sys.argv)>1:
    t=extract(sys.argv[1])
    if len(sys.argv)==3 and sys.argv[2]=='--emit':
        sys.stdout.write(t)
        raise SystemExit
    assert t==ledger.read_text(),'Numeric ledger differs'
else:t=ledger.read_text()
counts=Counter()
unique=set()
for r in t.splitlines()[1:]:
    p,i,c,v,src=r.split('\t')
    assert 1<=int(p)<=33 and min(int(i),int(c))>0 and pattern.fullmatch(v)
    if src in rowmark.values():assert any(src==tag and v in nums(k) for k,tag in rowmark.items())
    elif src=='bibliography':assert v in bib
    elif src in ('pagination','reference_or_index','equation','small_integer_or_index'):assert v in small
    else:assert context(int(p),v)==src,(r,context(int(p),v))
    counts[src]+=1
    unique.add(v)
print('Numeric ledger PASS',sum(counts.values()),'tokens,',len(unique),'distinct,',len(rowmark),'table lines,',len(counts),'classes')
print(dict(sorted(counts.items())))
