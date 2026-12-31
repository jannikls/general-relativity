"""Trace all decimal digit tokens in Poppler raw text. See README for the extraction convention."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O and PYTHONOPTIMIZE.")
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import Counter
import re,sys
getcontext().prec=130
base=Path(__file__).resolve().parents[1]
src=base/'src'
logs=base/'logs'
paper=Path(sys.argv[1])
raw=Path(sys.argv[2]).read_text().replace('−','-')
tex=(paper/'manuscript.tex').read_text()
bbl=(paper/'manuscript.bbl').read_text()
body,refs=raw.split('[1] Y. Sekiwa,')
refs='[1] Y. Sekiwa,'+refs
def log(name):return (logs/name).read_text()
def balls(s):
    return [(D(m),D(e)) for m,e in re.findall(r'\[([^\s\]]+) \+/- ([^\s\]]+)\]',s)]
def get(lines,prefix):
    return next(v for v in lines if v.startswith(prefix))
def integer(v):return (D(v),D(0))
def rounded(b,places):
    m,e=b
    unit=D(10)**(-places)
    x=m.quantize(unit)
    assert abs(m-x)+e<unit/2,(b,places)
    return format(x,'f')
def require(s):
    assert s in body,repr(s)
def needrow(row):
    assert re.search(r'^'+re.escape(row)+r'$',body,re.M),row
def numeric(text):
    return re.findall(r'[0-9]+(?:\.[0-9]+)*',text)
sources={}
def value(b,k,tag,exponent=0):
    t=rounded((b[0].scaleb(-exponent),b[1].scaleb(-exponent)),k)
    pattern=r'(?<![-0-9.])'+re.escape(t)+r'(?![0-9])'
    if exponent:pattern+=r'\s*×\s*10'+str(exponent)+r'(?![0-9])'
    assert re.search(pattern,body),t
    sources[t]=tag
    return t

# Independent order and column checks. Apply the rounding test to the
# full printed interval, for both precision blocks of every worker.
for worker in ('runA','runB','runC'):
    for bits in (256,512):
        def part(group):
            alltext=log(group+'-'+worker+'.txt')
            assert '0.9.0' in alltext.splitlines()[1]
            return alltext.split('bits='+str(bits)+'\n')[1].split('bits=')[0].splitlines()
        dim=part('dimensions')
        fields=part('fields')
        obs=part('observer')
        data=part('scattering')
        assert len(data)==163 and len(dim)==38
        assert '4D exact physical interior 2355 charged rotating equality 787' in dim
        assert 'CHECKS passed 2655 failed 0' in fields and '600 random' in fields[0]
        for d in (5,6,7):
            block=dim[dim.index('D '+str(d))+1:][:11]
            signs=[]
            for row in block[:4]:
                _,_,degree,_,*co=row.split()
                co=list(map(int,co))
                nz=[j for j,c in enumerate(co) if c]
                assert min(co)>=0 and len(co)==int(degree)+1 and nz==list(range(nz[0],nz[-1]+1))
                signs.append(f'{degree}[{nz[0]},{nz[-1]}]')
                if d==5 and row.startswith('strict'):
                    require(','.join(str(c) for c in co if c))
            needrow(str(d-3)+' '+' '.join(signs))
            (u,du),ratio,coefficient=balls(get(block,'RN sharp'))
            rho=(u.sqrt(),du/u.sqrt()+D('1e-100'))
            rn=get(block,'RN lukewarm t 1/2')
            mp=get(block,'MP lukewarm t 1/2')
            require(rn.split('y2 ')[1].split()[0])
            w,ys,rot,middle,floor=balls(mp)
            ab=mp.split('bracket ')[1].split(' w ')[0]
            needrow(f'{d} {ab} '+value(w,10,'MP bracket'))
            param=[rho,ratio,coefficient,floor,balls(rn)[0],middle]
            needrow(str(d)+' '+' '.join(value(v,12,'dimension D='+str(d)) for v in param))
            for family in ['RN','MP']:
                tests=[]
                for t in ('1/4','3/4'):
                    row=get(block,family+' lukewarm t '+t)
                    tests.append(value(balls(row.split('ratio ')[1])[0],10,family+' warm '+t))
                needrow((family+' ' if d==5 else '')+str(d)+' '+' '.join(tests))
        for p,w,k in [(1,35,[8,11,11,10,10]),(1,48,[8,10,12,12,12]),
                      (2,75,[8,10,10,9,9]),(2,93,[8,10,12,12,15])]:
            rows=[r for r in data if r.startswith(f'p {p} 100w {w} steps')]
            assert len(rows)==2
            for line in rows:
                sep,g,x,n,gen,slack=balls(line.split(' lambda ')[1])
                prefix=f'{p} 0.{w} '
                needrow(prefix+' '.join(value(v,q,'reference '+str(w)) for v,q in zip([x,g,n,gen,slack],k)))
                if w==75:
                    for b,dig in [(g,16),(n,16),(gen,14),(sep,19)]:value(b,dig,'graviton')
        assert len([r for r in data if '100w [' in r])==144
        for line in data:
            if not line.startswith('SUM '):continue
            _,p,N,tag,*_=line.split()
            band={'amp':'Lower','abs':'Upper'}[tag]
            needrow(f'{p} {N} {band} '+' '.join(value(v,12,'Gauss '+p+'/'+N+'/'+tag) for v in balls(line)))
        weight,lam=balls(get(obs,'chi 99/100'))
        value(weight,11,'period')
        value(lam,5,'Kerr parameter',-20)
        value(balls(get(fields,'C3 J_max'))[1],4,'warm endpoint',-7)
        for tag in ('theta','one','two'):
            value(balls(get(obs,tag+' 1.000'))[0],10,'rotor '+tag)
        ex=get(obs,'lukewarm')
        for q in ['3/10','71/100','201/10000','194829/1000000','20883/1250000']:
            assert q in ex
            require(q)
        assert 'Nariai u 3/10 Q2 3/100 D 1/25' in obs
        require('q2 = 3/100')
        require('1/100. Equality')
assert log('directA.log')==log('directC.log')
direct=log('directA.log').splitlines()
for line in direct:
    if line.startswith('bits depth'):
        needrow(' '.join(line.split()[5:10]))
        value(balls(line)[0],19,'angular convergence')
    if line.startswith('steps '):
        star,z=balls(line)
        value(star,16,'flux polynomial')
        value(z,20,'amplitude convergence')
    if line.startswith('Gamma '):
        for i,k in [(0,16),(2,16),(3,14)]:value(balls(line)[i],k,'graviton cross-check')
scalar=[]
for line in log('scalar.txt').splitlines():
    a,cut,g,tol=line.split()[1:8:2]
    items=dict(v.split('=') for v in line.split()[8:])
    scalar.append((a,f'({cut},{g})',items))
assert len(scalar)==10
for (a,q,f),(b,h,g) in zip(scalar[:5],scalar[5:]):
    assert a==b
    needrow(('0' if a=='0.0' else a)+' '+q+' '+value(integer(f['Sgen']),10,'scalar grid A')+' '+h+' '+value(integer(g['Sgen']),10,'scalar grid B'))
    if a=='0.0':value(integer(f['E']),4,'scalar energy',-5)
    if a=='0.1':
        for s,k in [(f,6),(g,7)]:
            value(integer(s['Gmax']),7,'finite overshoot')
            value(integer(s['minrate']),k,'minimum slack',-14)
    if a=='0.5':value(integer(g['minrate']),7,'minimum slack',-32)
    if a=='0.99':value(integer(f['sr_Sgen']),10,'scalar gain')
names=[]
for file in sorted(src.glob('*.lean')):
    code=file.read_text()
    n=len(re.findall('^theorem ',code,re.M))
    require(file.stem+' '+str(n)+' ')
    names+=re.findall('^theorem (\\S+)',code,re.M)
assert len(names)==115 and 'Lean (version 4.37.1,' in log('build.log')
assert log('mutants.log').count('REJECT ')==35 and log('extra.log').count(' REJECT ')==12
assert '944 both radii 24' in log('transcript.log')
for num in [115,35,12,47,2355,787,600,2655,152,144,944,24]:require(str(num))
assert '4.37.1' in body and '0.9.0' in body

# Structural tokens have different evidence from numerical results.
# Displayed exponents, coefficients and parameters are compared with the
# mathematical source. Running numbers and references have separate tests.
pages=raw.rstrip('\f').split('\f')
for p,page in enumerate(pages[1:],2):
    assert page.splitlines()[0]==str(p),p
citations=re.findall(r'^\[(\d+)\] ',refs,re.M)
assert [int(i) for i in citations]==list(range(1,1+bbl.count('\\bibitem{')))
bibnums=set(numeric(re.sub(r'\\href\{[^}]+\}', '', bbl)))
for ident in re.findall(r'arXiv:([\w./-]+?)\.(?=\s|$)',bbl):
    assert ident in refs,ident
params={'0.99','0.35','0.75','0.48','0.93','0.09','0.96','0.1','0.5','0.9'}
assert D('0.96')==1-D(2)/50
assert '(9)/100' in (src/'band.py').read_text()
assert '(99)/100' in (src/'modes.py').read_text()
refnums=set('4.7 4.14 2.3 2.6 2.12 2.14 5.13 5.14 2.1 2.4 2.9 2.20 2.31 3.2 3.24 3.27 3.8 3.19 3.23 3.4 3.6 3.10 3.11 3.16 3.18 2.8 2.10 3.28 3.33 2.15 2.16 6.32 6.34 6.37 6.38 6.39 7.14 7.22 4.3 2.7 3.5 3.104 3.105 6.2 4.13 4.12'.split())
# Reconcile multiplicities as well. Page, equation, citation, theorem
# and figure numbers are generated by the class, outside source literals.
def compare_counts(x,y,tag):
    a=Counter(numeric(x))
    b=Counter(numeric(y))
    assert a==b,(tag,a-b,b-a)
    print(tag,sum(a.values()))
literature=re.sub(r'\\href\{[^}]+\}', '', bbl)
literature=re.sub(r'\\begin\{thebibliography\}\{99\}', '', literature)
reftext=re.sub(r'\f\d+\n','\n',refs)
compare_counts(literature,re.sub(r'^\[\d+\] ','',reftext,flags=re.M),'Bibliographic literals')
paperbody=re.sub(r'\f\d+\n','\n',body)
citkeys=re.findall(r'\\bibitem\{(\w+)\}',bbl)
citeidx=[str(citkeys.index(key)+1) for key in re.findall(r'\\cite\{(\w+)\}',tex)]
assert Counter(citeidx)==Counter(re.findall(r'\[(\d+)\]',paperbody))
paperbody=re.sub(r'\[\d+\]','',paperbody)
eqrefs={}
for roman,digit in re.findall(r'\(([IVX]+)\.(\d+)\)',paperbody):
    eqrefs.setdefault(roman,[]).append(int(digit))
for roman,seq in eqrefs.items():
    assert set(seq)==set(range(1,max(seq)+1)),(roman,seq)
assert sum(len(seq)-max(seq) for seq in eqrefs.values())==tex.count('\\eqref{')-1
paperbody=re.sub(r'\([IVX]+\.\d+\)','',paperbody)
for key in ('Lemma','Theorem','Proposition'):
    labels=re.findall(key+r'\s+(\d+)',paperbody)
    assert max(map(int,labels))==tex.count('\\begin{'+key.lower()+'}')
paperbody=re.sub(r'(?:Lemma|Theorem|Proposition|FIG\.|Fig\.|Figure)\s+\d+','',paperbody)
visual={}
for p,page in enumerate(pages,1):
    if 'FIG. ' in page:
        j=int(re.search(r'FIG\. (\d+)',page)[1])
        name=['charges','dimensions','scattering'][j-1]
        f=(base/'figures'/(name+'.tex')).read_text()
        text='\n'.join(re.findall(r'^\\node.*?\) \{(.*)\};',f,re.M))
        prefix=page.split('FIG. ')[0].split('\n',1)[1]
        compare_counts(text,prefix,'Figure '+str(j))
        visual[p]=len(prefix.splitlines())+1
        paperbody=paperbody.replace(prefix,'',1)
assert len(visual)==3
source=tex.split('\\begin{document}')[1]
source=source.replace('.53\\columnwidth','').replace('\\frac13','1 3').replace('\\frac43','4 3')
source=re.sub(r'\\hspace\{\d+mm\}','',source)
compare_counts(source,paperbody,'Main mathematical and textual literals')
mathnums=set(numeric(tex))
numbers={'115','2355','787','600','2655','944','152','144','47'}
numre=re.compile(r'[0-9]+(?:\.[0-9]+)*')
ledger=['page\tline\ttoken\tevidence']
counts=Counter()
unknown=[]
for p,page in enumerate(pages,1):
    for line_no,line in enumerate(page.splitlines(),1):
        for match in numre.finditer(line):
            n=match.group()
            pos=match.start()
            signed=('-' if pos>0 and line[pos-1]=='-' else '')+n
            start=raw.index(page)+sum(len(l)+1 for l in page.splitlines()[:line_no-1])+pos
            if line_no==1 and p>1 and n==str(p): tag='pagination'
            elif start>=len(body):
                if pos==1 and line.startswith('[') and n in citations:tag='reference index'
                elif n in bibnums:tag='bibliography'
                else:tag=None
            elif signed in sources:tag=sources[signed]
            elif n in ('4.37.1','0.9.0'):tag='software versions'
            elif 1<line_no<=visual.get(p,0):tag='figure text'
            elif n in params and n in mathnums:tag='parameters'
            elif n in refnums and n in mathnums:tag='literature locator'
            elif n in numbers:tag='test counts'

            elif '.' in n:tag=None
            elif re.search(r'\([IVX]+\.$',line[:pos]):tag='equation index'
            elif re.search(r'\[$',line[:pos]) and line[match.end():].startswith(']') and n in citations:tag='citation'
            elif re.search(r'(?:Lemma|Theorem|Proposition|FIG\.|Fig\.|Figure)\s+$',line[:pos]):tag='numbered statement or figure'
            elif n in mathnums:tag='integer in mathematical source'
            else:tag=None
            if not tag:unknown.append((p,line,n))
            counts[tag]+=1
            ledger.append(f'{p}\t{line_no}\t{signed}\t{tag}')
if unknown:raise ValueError(unknown)
assert len(ledger)-1==len(numeric(raw))
Path(sys.argv[3]).write_text('\n'.join(ledger)+'\n')
print('Pages',len(pages),'reference entries',len(citations))
print('All interval roundings, direct and floating comparisons and table rows matched.')
for tag,count in sorted(counts.items()):print(tag,count)
print('Numeric tokens matched',len(ledger)-1,'of',len(numeric(raw)),'unclassified',len(unknown))
