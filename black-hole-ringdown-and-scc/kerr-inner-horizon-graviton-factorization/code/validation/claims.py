"""Verify the printed numerical tables and computed values against the supplied certificates."""
from pathlib import Path
import contextlib,subprocess,re,sys,io,os,runpy,csv
from fractions import Fraction as F
from flint import arb as A,ctx
assert __debug__
root=Path(__file__).resolve().parents[1]
pdf=Path(sys.argv[1]).resolve()
raw=subprocess.check_output(['pdftotext','-raw',str(pdf),'-'],text=True)
text=''.join(raw.split()).replace('−','-')
def check(s):
    assert ''.join(s.split()) in text,s
def get(d):
    os.chdir(root/d)
    with contextlib.redirect_stdout(io.StringIO()):
        return runpy.run_path('verify.py')
geom=get('geometry')
polar=get('polar')
def shown(x):
    x={'.00002269':'2.269e-5','.000004945':'4.945e-6','.000002121':'2.121e-6'}.get(x,x)
    m,*e=x.split('e')
    if m.startswith('.'):m='0'+m
    return m+('×10'+e[0] if e else '')
def mila(x):return f'{x//1000}.{x%1000:03d}'
def balls(line):return [A(k) for k in re.findall(r'\[[^]]+\]',line)]
def block(d,job):
    for h in polar['hosts']:
        lines=(root/d/'logs'/(job+'-'+h+'.log')).read_text().splitlines()
        for i,l in enumerate(lines):
            if l.startswith('BEGIN '):
                yield lines[i+1:lines.index(l.replace('BEGIN','PASS'),i)]
def unique(lines,name):
    a=[l for l in lines if l.startswith(name+' ')]
    assert len(a)==1,(name,len(a))
    return balls(a[0])
def around(value,x,eps): assert abs(value-A(x))<A(eps),(value,x,eps)
check('28950')
check('2312225')
check('1156/225')
jet=(F(5,2)+F(9,10))**2/2
assert jet==F(289,50) and jet/F(3,4)**2==F(2312,225)==2*F(1156,225)
assert F(128,9)*F(6,5)/20000/(6*4**6)==F(1,28800000)<F(1,10**6)
print('PASS fixed-screen coefficient, affine conversion, mean, logarithmic strip budget')
old={s:(lo,hi,P,n) for s,lo,hi,P,n in (map(int,l.split()) for l in (root/'geometry/data/bands.txt').read_text().splitlines())}
for s,(u,v,P,j) in geom['windows'].items():
    L,band,finite,uniform=geom['limits'][s]
    lo,hi,H,N=old[s]
    assert (lo,hi,H)==(u,v,P)
    check(f'{mila(s)} [{mila(u)},{mila(v)}] ({P},{N}) {j} {shown(uniform)} {shown(band)} {L} {shown(finite)}')
for lines in block('geometry','kerr'):
    around(unique(lines,'density_1000')[0],'0.5738540460','5e-11')
check('0.5738540460')
print('PASS five subbands and finite sums, density probe')
bands=polar['bands']
spec={(s,l):(u,v,P,n) for s,l,u,v,P,n in bands}
assert len(spec)==37
check('37 bands, 1277 panels and 44233 Gaussian nodes')
for l in range(2,12):
    cells=[]
    for s in polar['budgets']:
        if (s,l) not in spec:cells.append('—')
        else:
            u,v,p,n=spec[s,l]
            cells.append(f'({p},{n})')
    u,v,p,n=spec[500,l+10]
    check(str(l)+''.join(cells)+str(l+10)+f'({p},{n})')
for s,(L,S,O,T,C,_,loss8) in polar['budgets'].items():
    inf=polar['infinite'][s]
    check(' '.join([mila(s),str(L+1),*map(shown,[S,O,T,C,inf])]))
    i,j,*_=spec[s,2]
    h,k,*_=spec[s,3]
    assert all(spec[s,l][:2]==(h,k) for l in range(3,L+1))
    check(f'{mila(s)} {L} [{mila(i)},{mila(j)}] [{mila(h)},{mila(k)}] {shown(S)}')
    assert len(re.findall(re.escape(shown(C))+r'(?![0-9])',raw))==3
    gap=F(S)-F(O)-F(T)-F(C)
    assert gap>0
    if s==956:
        assert gap==F('5.499466e-8') and F(C)+gap==F('.32806705499466')
        check('5.499466×10-8')
        check('0.32806705499466')
    check(shown(loss8))
    print('PASS polar floors',s,shown(C),'slack',gap)
for lines in block('polar','low'):
    a,b,c=unique(lines,'LOW '+lines[0].split()[1]+' 500 4')
    around(a+A(0,b.upper()),'-9.2384e-4','5e-9')
check('-9.2384×10-4')
for ln in (root/'checks/grid.log').read_text().splitlines():
    if ' 500 cells ' in ln:
        o,t,*_=balls(ln)
        assert o<A('.005609') and t<A('.002678')
check('0.005609');check('0.002678')
for lines in block('polar','modes'):
    modes=[l for l in lines if l.startswith('MODE ')]
    assert len(modes)==57
    G,n,c,p,e=unique(modes,'MODE 500 2 4 2 850')
    around(c,'-7.15783e-6','5e-12')
    worst=max(modes,key=lambda l:float(balls(l)[-1].upper()))
    if balls(worst)[-1]>A('1e-54'):assert worst.startswith('MODE 990 0 2 2 1180 ')
    else:assert balls(worst)[-1]<A('1.392394e-55')
for x in ['-7.15783×10-6','1.128571×10-48','1.13×10-48','1.392394×10-55']:check(x)
master=list(csv.DictReader((root/'geometry/data/master.csv').open()))
assert sum(r['Q100_s_l_w100'].startswith('0_') for r in master)==36
assert sum(bool(r['Ev']) for r in master)==54
rn=next(r for r in master if r['Q100_s_l_w100']=='95_1_4_11')
assert float(rn['TeukEv'])==0 and float(rn['relEv'])==1
around(A(rn['Ev']),'-1.35257e-21','5e-27');check('-1.35257×10-21')
print('PASS angular and radial test values, discrepancies, comparison caveat')
for sp,width,ref,cap,lo,hi in [(900,'0.600','-1.107879520871','0.000220168','-1.10810','-1.10765'),(990,'0.150','-0.175576702101','0.003439984','-0.17902','-0.17213')]:
    check(f'{mila(sp)} {width} {ref} {cap} [{lo},{hi}]')
    for lines in block('polar','pv'):
        w,r,c,_=unique(lines,'PV '+lines[1].split()[1]+' '+str(sp))
        assert w.overlaps(A(width)) and c<A(cap)
        around(r,ref,'5e-13')
        assert r-c>A(lo) and r+c<A(hi)
for tag,j,x in [('0.9',22,'-4.2276457121'),('0.9',60,'-4.2310804377'),('0.99',22,'-0.5875015842'),('0.99',60,'-0.5875019356')]:
    lines=[l for l in (root/'transform/transform.log').read_text().splitlines() if l.startswith(f'ARCHIVE {tag} 36 {j} ')]
    assert len(lines)==2
    for l in lines:around(balls(l)[-1],x,'5e-11')
    check(x)
print('PASS principal-value reference rounding, caps, enclosures and four finite transforms')
assert 3*2*2*(5+4)==108 and len(list((root/'geometry/logs').glob('*.log')))==15 and len(list((root/'polar/logs').glob('*.log')))==12
for name,count,k in [('Focus',19,5),('Kerr',14,12)]:
    assert len(re.findall(r'^theorem ',(root/f'proofs/{name}.lean').read_text(),re.M))==count
    assert (root/'proofs/compiler.txt').read_text().count('REJECT '+name+' ')==k
check('108 runs');check('Lean 4.37.1 checks 19');check('and 14 on the product')
for x in ['0.0391744','0.0238584','0.0149923']:check(x)
check('These are benchmarks for a future calculation.')
print('PASS run and proof counts. Three equatorial targets are explicitly unproved.')

