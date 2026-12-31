"""Check pdftotext -layout output against the public certificate, with a record per token.
Usage from the release root: python3 controls/pdf_tokens.py paper/extracted.txt paper/references.bib
"""
import re,sys,csv,json
from pathlib import Path as P
from fractions import Fraction as F
from decimal import Decimal as D, ROUND_CEILING
from collections import Counter
assert __debug__
pages=P(sys.argv[1]).read_text().rstrip('\f').split('\f')
bib=P(sys.argv[2]).read_text()
assert len(pages)==33
pat=re.compile(r"\d+(?:,\d{3})*(?:\.\d+)?")
def tokens(s):return [n.replace(',','') for n in pat.findall(s)]
def read(p):return list(csv.reader(open(p)))[1:]
def get(p):return P(p).read_text()
rows=read('data/cover.csv')
ledger=json.load(open('data/ledger.json'))
lat=read('data/latitude.csv')
prev=F(12,37)
by={}
def add(tag,*xs):
    for x in xs:by[str(x).replace(',','')]=tag
def micro(tag,*xs):
    for x in xs:add(tag,x,f'{D(x)/1000000:.6f}')
for ix,r in enumerate(rows,1):
    i,name,left,right,closed,*rest=r
    g,d,h,p,t,c,n=map(int,rest)
    assert int(i)==ix and F(left)==prev<F(right)<=1 and int(closed)==int(ix!=310)
    assert n==g+c-d-h-p-t>=13296 and min(g,d,h,p,t,c)>=0
    prev=F(right)
    if ix in (1,3,10,11,20,21,28,29,36,37,251,295,306,307,308,309,310):
        add('spin endpoints',*tokens(left+' '+right))
        micro('cover budget',g,d,h,p,t,c,n)
assert ix==310 and prev==1
for l,h in [(1,10),(11,20),(21,28),(29,36),(37,306),(307,310)]:
    add('block extent',l,h)
    micro('block floor',min(int(r[-1]) for r in rows[l-1:h]))
for r in read('prior/cover.csv'):add('ordinary and scaled',*r[-4:-1])
for r in get('records/minimum.txt').splitlines():add('minimum replay',*tokens(r))
assert '1/1000' in get('controls/mst.hpp')
add('tail contraction',str(D(1)/1000))
direct=[tuple(map(int,l.split())) for l in get('data/wings.inc').splitlines()]
cuts=[max(m for m,l in direct if m>=8 and l-m==k) for k in range(20)]
add('direct cutoffs',*cuts)
for i,(row,pairs) in enumerate(ledger):
    l,r,g,d,h,o,t,n=row
    block=lat[(9-i)*256:(10-i)*256]
    assert len(block)==256
    assert min(int(a[-1]) for a in block)==n
    nets=[a-b-d-o-t for a,b in pairs]
    assert min(nets)==n
    micro('paired and uniform',abs(min(a for a,b in pairs)-pairs[0][1]-d-o-t),n)
    for j,(a,b) in enumerate(pairs):
        indices=[int(v[1]) for v in block if int(v[2])==j]
        assert min(int(block[k][3]) for k in indices)==a
        assert all(int(block[k][4])==b for k in indices)
        add('panel edges',min(indices),max(indices))
        if i in (0,2):
            micro('latitude budget',a,b,nets[j])
            add('bar label',f'{D(nets[j])/1000000:.2f}')
    if i==2:micro('third subtotal',g-d-o-t)
micro('axis',int(lat[9*256][3]))
for f in [F(1,3)-F(12,37),F(135,377)-F(12,37),F(1,2)-F(18700,37469),F(25,37),F(2500,37)]:
    add('derived rational',f.numerator,f.denominator)
add('rounded fractions',f'{12/37:.6f}',f'{2500/37:.4f}')
add('unclipped chart',*tokens(str(F(4000000*7464100,4000000000000+7464100**2))))
for key in ['PROOF.md','INTERMEDIATE_MODE_CLOSURE.md','SCOPE.md','Summary.md','DISCOVERY.md','UNIFIED_THEOREM.md','COVER_TABLE.md']:
    for n in tokens(get(key).replace(',',' ')):by.setdefault(n,'analytic record '+key)
math=get('logs/math.log')
for a,e in zip(re.findall(r'^padding \d+ (\S+)',math,re.M),(8,6,0)):
    add('outward padding',str((D(a)*(10**e)).quantize(D('0.001' if e else '0.000001'),rounding=ROUND_CEILING)))
ratios=[D(x) for r in re.findall(r'ratios \[(.*?)\]',math) for x in r.split(',')]
add('exterior ratio',f'{max(ratios):.9f}')
mst=get('logs/loop.log')
for nu,r in re.findall(r'nu \[([0-9.]+) .*?scaled \[(-[0-9.]+) ',mst):
    add('MST comparison',f'{D(nu):.17f}',f'{abs(D(r)):.18f}')
for line in get('logs/angle.log').splitlines():
    if line.startswith('PASS'):add('instrumentation',*tokens(line))
check=get('logs/verify.log')
for line in check.splitlines():
    if line.startswith('third grouped contributions'):
        micro('offset charges',*map(int,line.split()[-4:]))
    if line.startswith(('PASS','Matched keys','BLOCK','REJECTED','ORIGINAL','256 direct','512 direct')):add('verification',*tokens(line))
assert len(get('records/payloads.txt').splitlines())==7214
assert get('logs/lean.log').count('MUTANT_REJECTED ')==30
decl=get('logs/declarations.log')
assert 'AXIOMS PASS 369' in decl and decl.count('LIVE REJECT ')==6
assert get('logs/lean.log').count('4.37.1')>=1
assert sum(int(l.split()[1]) for l in get('records/inventories.tsv').splitlines()[1:])==1481
add('run counts and version',4.37,15,36,369,121,1481,3607,7214,309,618,2560,1955,2098,380,377,151,116,384,120)
for name in 'field axis peaks summit fine low rest wings'.split():add('trial count',len(get('data/'+name+'.txt').splitlines()))
for x in ['0.01','0.1','0.345','0.5','0.7','0.9','305']:
    assert x in get('figures/draw.py') or x.lstrip('0') in get('figures/draw.py')
    add('plot ticks',x)
# Finite register for analytic constants, displayed indices and typographic joins.
# E.g. D_0^2 becomes D02 in layout text, powers lose vertical positioning.
add('joined sub/superscripts','02',105,106,108,109,253)
add('angular and radial formulas',96,144,126,112,98,97,196,393,34,32,14,39,45,24,16,56,57,99,557,558,158,165,184,190,195,206,216,226,236,255,515)
add('MST brackets and trial parameters','0.10','0.03','0.04','1.035','1.7','2.1',48,76,90)
add('figure and source references',2026,31,'1.1','0.1')
add('fixed chart units',2000000,4000000,10800000,12000000,16000000000)
add('finite block sizes',274,300,310,3400,3401,839,840,295)
for i in range(0,34):by.setdefault(str(i),'indices, notation, structure')
bt=set(tokens(bib))|set(map(str,range(1,26)))
for id in set(re.findall(r'arXiv:([\d.]+)',bib)):assert 'arXiv:'+id in pages[-1]
body='\n'.join(pages[:25])
for text in ['0.013296','1.187196','1.867073','0.324324','67.5676','0.30','0.25','297,618','7,214','3,607','1,481','4.37.1']:
    assert text in body,text
for value in ['0.013296','1.187196','1.867073']:
    assert not re.search(r'[−-]\s*'+re.escape(value),body)
assert '−0.495843' in body and '−2.615344' in body
# Check entire table records, including the sign and ordering of every bridge comparison.
compact=' '.join(body.split())
for i,(row,pairs) in enumerate(ledger,1):
    l,r,g,d,h,o,t,n=row
    f=min(a for a,b in pairs)-pairs[0][1]-d-o-t
    idx=next(a[1] for a in lat if int(a[0])*2==l and int(a[-1])==n)
    assert f'{i} {f} {n} {idx}'.replace('-','−') in compact
    if i==1:
        for j,(a,b) in enumerate(pairs):
            where=[int(v[1]) for v in lat if int(v[0])*2==l and int(v[2])==j]
            text=f'{j} {min(where)}–{max(where)} '+(['0']+[f'{k/100:.2f}' for k in range(12,43,6)])[j]+f' {a/1e6:.6f} {b/1e6:.6f}'
            assert text in compact,text
for k in range(5):
    assert ' '.join(f'{i} {cuts[i]}' for i in range(k,20,5)) in compact
for a,b in ((1,10),(11,20),(21,28),(29,36),(37,306),(307,310)):
    assert f'{a}–{b} {rows[a-1][2]} {rows[b-1][3]} '+str(min(int(r[-1]) for r in rows[a-1:b])) in compact
audit=[];unmatched=[];nr=0
for page,s in enumerate(pages,1):
    for line,txt in enumerate(s.splitlines(),1):
        nums=tokens(txt)
        if not nums:continue
        row=False
        if 26<=page<=32 and len(txt.split())==10 and txt.split()[0].isdigit():
            r=rows[nr]
            assert txt.split()==r[:1]+r[2:4]+r[5:],(nr,txt,r)
            nr+=1;row=True
        for seq,x in enumerate(nums,1):
            if row:reason='exact CSV row '+str(nr)
            elif page==33:reason='bibliography' if x in bt or x=='33' else ''
            elif 26<=page<=32:
                reason='appendix header' if x in tokens('1 10 6 26 27 28 29 30 31 32 41 85 86 130 131 175 176 220 221 265 266 310') else ''
            else:reason=by.get(x,'')
            if not reason:unmatched.append((page,line,x,txt))
            audit.append((page,line,seq,x,reason))
assert nr==310 and len(audit)==sum(len(tokens(s)) for s in pages)
for q in unmatched[:20]:print(q)
assert not unmatched,Counter(u[2] for u in unmatched)
with open('numbers.tsv','w') as f:
    print('page','line','position','number','basis',sep='\t',file=f)
    for q in audit:print(*q,sep='\t',file=f)
print('PASS',len(audit),'of',len(audit),'numeric tokens, including',nr,'complete CSV rows')
print('Classes',Counter(x[-1].split()[0] for x in audit))
