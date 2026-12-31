"""Reconcile raw Poppler numeric tokens with typesetting inputs and certificate records."""
if not __debug__:raise SystemExit("Verification requires Python assertions.")
import re,sys,json
from collections import Counter
from decimal import Decimal as D, getcontext
from pathlib import Path
from fractions import Fraction as Q
getcontext().prec=70
book=Path(sys.argv[1])
raw=(book/'raw').read_text()
tex=(book/'manuscript.tex').read_text().split(r'\begin{document}',1)[1]
aux=(book/'manuscript.aux').read_text()
bbl=(book/'manuscript.bbl').read_text()
def tokens(s):
    return re.findall(r'\d+(?:\.\d+)*',s)
def same(a,b,name):
    x=Counter(a);y=Counter(b)
    assert x==y,(name,'observed only',x-y,'expected only',y-x)
    print(name,len(a),'normalized numbers')
pages=raw.split('\f')
assert pages.pop()=='' and len(pages)==32
for i in range(1,len(pages)):
    head,rest=pages[i].split('\n',1)
    assert head==str(i+1),(i,head)
    pages[i]=rest
body,bibliography='\n'.join(pages).split('[1] OpenAI,',1)
bibliography='[1] OpenAI,'+bibliography
cites=dict(re.findall(r'\\bibcite\{(.+?)\}\{\{(\d+)\}',aux))
labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
assert len(cites)==22
refs=re.split(r'\\bibitem\{(.*?)\}',bbl)[1:]
expected=[]
for key,entry in zip(refs[::2],refs[1::2]):
    expected += [cites[key]] + tokens(re.sub(r'\\href\{[^}]*\}','',entry))
assert tokens(bibliography)==expected
print('Bibliography in order',len(expected))
# Match the figure labels against the separate PDF streams and the declared scales.
figures=[]
for name,nums in [
 ('profiles','0 0.1 0.2 0.3 0.4 0.5 10 2 10 1 1 10 0 0.2 0.4 0.6 0 1 2 3 3.4 0 1.26 3.4 2 3 2 2 0 4 0 3'),
 ('branch','0 0.1 0.2 0.3 0.4 0.5 0 0.2 0.4 0.6 0.8 1 2 4 2 1'),
 ('spin','0.965 0.97 0.98 0.99 1 0 0.25 0.5 0.75 1 0.64 0.7 0.8 0.9 1 10 11 10 9 10 7 10 5 10 3 0.727 400 2 3 0.64015')]:
    fig=(book/(name+'.txt')).read_text().strip()
    assert tokens(fig)==nums.split(),(name,tokens(fig))
    figures+=tokens(fig)
# Reconstruct display counters by section and row, then the numbers of cited labels.
source=re.sub(r'\\(?:hspace|vspace|label)\{[^}]*\}','',tex)
source=re.sub(r'\\setlength\{[^}]*\}\{[^}]*\}','',source)
source=re.sub(r'\\(?:eqref|ref)\{(.*?)\}',lambda m:' '+labels[m[1]]+' ',source)
def cite(m):
    ns=[cites[k] for k in m[1].split(',')]
    if len(ns)>2:
        assert list(map(int,ns))==list(range(int(ns[0]),int(ns[-1])+1))
        ns=[ns[0],ns[-1]]
    return ' '+' '.join(ns)+' '
source=re.sub(r'\\cite\{(.*?)\}',cite,source)
nums=[]
for sec in source.split(r'\section{')[1:]:
    count=0
    for kind,inner in re.findall(r'\\begin\{(align|equation)\}(.*?)\\end\{\1\}',sec,re.S):
        count+=1 if kind=='equation' else 1+inner.count(r'\\')-inner.count(r'\nonumber')
    nums+=list(map(str,range(1,count+1)))
print('Display numbers',len(nums))
assert len(re.findall(r'\\begin\{(?:theorem|proposition|lemma|corollary)\}',source))==15
nums+=list(map(str,range(1,16)))+['1','2','3']
# TeX unbraced one-digit fractions. Split bases from raised exponents in Poppler.
source=re.sub(r'\\t?frac(\d)(\d)',r' \1 \2 ',source)
source=source.replace(r'\ind_', ' 1_')
expected=tokens(source)+nums+figures
joined={'103':'10 3','109':'10 9','0.322':'0.32 2','7.722':'7.72 2',
        '61':'6 1','254':'25 4','26002':'2600 2','4003':'400 3',
        '0.3253':'0.325 3','500002':'50000 2'}
assert body.count('61{F>4}')==3
body=body.replace('Sk, 106','Sk, 10 6')
observed=[y for x in tokens(body) for y in joined.get(x,x).split()]
same(observed,expected,'Main text, cross references, displays and graphics')
print('Raw numeric tokens',len(tokens(raw)))

# Test the reported quantities separately from transcription and layout.
def read(f):return Path(f).read_text()
def balls(s):
    return [(D(m)-D(r),D(m)+D(r)) for m,r in re.findall(r'\[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',s)]
ind=read('logs/independent.txt')
primary=read('logs/C.domain')
weights=json.loads(read('weights/full.json'))
codes='\n'.join(read('src/'+s+'.py') for s in ('domain','profiles','poynting','legacy'))
assert len(weights['x'])==228 and weights['x'][0]==3000 and weights['x'][-1]==60000000
assert len(weights['rows'])==25 and weights['rows'][-1][0]==3400
assert len(read('weights/witness.txt').splitlines())==589
assert ind.count("'BKS': 40, 'flow': 501} depth 16")==2 and ind.count('radii 1540')==2
assert ind.count('cells 227 x 25 Bernstein pieces 85')==2
assert primary.count("'IMCF': 638, 'splits': 682, 'depth': 16, 'BKS': 48")==2
assert read('logs/C.profiles').count('common equator subdivision 1508 boxes 25 profiles')==2
assert read('logs/legacy.txt').count('106 strips 589 witnesses 607 nodes')==2
assert read('logs/Certificate.log').count('depends on axioms:')==78
assert read('logs/Mutants.log').count(': error:')==26
assert sum(len(re.findall(r'^(?:PROFILE|DOMAIN|LEGACY|POYNTING) PASS (?:256|512)',read('logs/'+h+'.'+kind),re.M)) for h in 'ABC'
           for kind in ['profiles','domain','legacy','poynting'])==24
for bits in ('256','512'):
    assert read('logs/controls.txt').count('REJECT '+bits+' ')==13
assert '256 and 512 bits, giving 24 successful replays' in body
for line in primary.splitlines():
    if 'quadratic' in line:
        for text,(lo,hi) in zip(['0.64015','0.3695','0.9504'],balls(line),strict=True):
            assert lo<=D(text)<=hi and text in body
    if line.startswith('corner'):
        assert balls(line)[3][0]>D('0.613')
assert D('0.9504')*100==D('95.04') and '95.04%' in body
for text,ratio in {
    '0.64015':(64015,100000),'0.3695':(3695,10000),'0.9504':(9504,10000),
    '0.403':(403,1000),'0.505':(505,1000),'0.67':(67,100),'0.65':(65,100),
    '0.32':(32,100),'0.104':(104,1000),'0.01':(1,100),'3.399':(3399,1000),
    '1.26':(126,100),'1.93':(193,100),'9.86':(986,100),'1.00001':(100001,100000),
    '0.9656':(9656,10000),'0.613':(613,1000),'0.328':(328,1000),
    '0.565':(565,1000),'0.941':(941,1000)
}.items():
    assert 'r(%d,%d)'%ratio in codes and Q(text)==Q(*ratio) and text in tokens(source),text
assert Q('7.72')==4*Q('1.93') and Q('7.72')*Q('0.32')==Q('2.4704')
assert Q('0.505')*8/5==Q('0.808') and 1-400*Q(1,25)**2==Q('0.36')
assert 4*(Q(236,25)+88+Q(3,25**4))<400 and '400j2/3' in raw
assert 400**3<Q('0.325')**3*50000**2 and Q(400,2600**2)<Q('0.00006')
for line in ind.splitlines():
    if line.startswith('z '):
        digits=['0.528385725295038819','0.726901455009576122','0.965661926466734254']
        for d,(lo,hi) in zip(digits,balls(line),strict=True):
            assert d in body and D(d)<=lo<=hi<D(d)+D('1e-18')
        assert D('0.9656619264667')<lo<=hi<D('0.9656619264668')
        assert D('0.7265')<balls(line)[1][0]<balls(line)[1][1]<D('0.7275')
    if line.startswith('cells '):
        assert balls(line)[0][1]<D('0.401231') and balls(line)[1][0]>D('3.99e-6')
    if line.startswith('radii '):
        assert balls(line)[0][0]>D('6.79e-8') and balls(line)[1][0]>D('2.50e-5')
# Verify the sign and every rounded entry of Table I at both precisions.
table=body.split('TABLE I.',1)[1].split('The two densities',1)[0].replace('−','-')
rows=[tuple(map(D,l.split())) for l in table.splitlines() if re.match(r'^-?0\.\d\d ',l)]
assert len(rows)==8
for bits in ['256','512']:
    data=[l for l in read('logs/algebra.txt').splitlines() if l.startswith(bits+' ')]
    for (a,q,e),line in zip(rows,data,strict=True):
        assert (a*100,q*100)==tuple(map(D,line.split()[1:3]))
        if 'E/a 0 K/a' in line:assert e==0
        else:
            lo,hi=balls(line)[0]
            assert e-D('5e-9')<lo<=hi<e+D('5e-9')
rows=body.split('Object Primary Independent',1)[1].split('A separate family',1)[0]
assert list(map(int,tokens(rows)))==[227,227,25,25,1508,1540,16,24,638,501,48,40,686,541,16,16]
print('Targets, small-spin bracket and digits, profile margins, counts and both tables PASS')
# The ordered list detects later numerical substitutions even if counts are preserved.
ledger=Path('logs/pdf_tokens.tsv')
ordered='page\tindex\ttoken\n'+''.join(f'{p}\t{i}\t{x}\n'
    for p,s in enumerate(raw.split('\f')[:-1],1) for i,x in enumerate(tokens(s),1))
if sys.argv[2:]==['--record']:
    with ledger.open('x') as out:out.write(ordered)
else:assert ledger.read_text()==ordered
assert len(tokens(raw))==2587
print('Full extraction PASS',len(tokens(raw)),'of',len(tokens(raw)),'tokens')
