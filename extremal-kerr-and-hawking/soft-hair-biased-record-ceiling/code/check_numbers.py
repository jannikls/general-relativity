"""Verify pdftotext -raw tokens against the source, figure labels and certificates.
Run with Python 3.11+ in this collection. See README.md for the argument order.
"""
from pathlib import Path
from collections import Counter
import re, json, sys, hashlib
from decimal import Decimal as D, getcontext, ROUND_FLOOR
getcontext().prec=70
assert __debug__
root=Path(__file__).resolve().parent
def read(name):return (root/name).read_text()
raw,src=Path(sys.argv[1]),Path(sys.argv[2])
pdf=raw.read_text()
tex=(src/'manuscript.tex').read_text()
bbl=(src/'manuscript.bbl').read_text()
bib=(src/'references.bib').read_text()
pattern=r'\d{1,3}(?:,\d{3})+\.\d+|\d+(?:\.\d+)*'
nums=lambda s:re.findall(pattern,s)
def require(cond, detail):
    if not cond: raise AssertionError(detail)
def compare(a,b,name):
    x,y=Counter(a),Counter(b)
    require(x==y,(name,'extra',x-y,'missing',y-x))
roman='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI XVII'.split()
# Flattened super/subscripts, including the 0 followed by the factor 2
# in the regularizer. The denominator 3.492 is cubed and 0.77 is squared.
joined={'161':'16 1','1026':'10 26','1024':'10 24','3.4923':'3.492 3',
        '1010':'10 10','5108':'5 108','106':'10 6','220':'2 20','222':'2 22',
        '1011':'10 11','1013':'10 13','02':'0 2','1012':'10 12','109':'10 9',
        '0.772':'0.77 2','1025':'10 25'}
def normalized(t):return joined.get(t,t).replace(',','').split()
pages=pdf.split('\f')
if pages[-1]=='':pages.pop()
assert len(pages)==33
def content(i,page):
    if i==1:return page
    assert page.startswith(str(i)+'\n')
    return page.split('\n',1)[1]
txt='\n'.join(content(i,p) for i,p in enumerate(pages,1))
assert not re.search(r'[\x00-\x08\x0b\x0e-\x1f]',txt)
body,refs=txt.split('released as research data.')
# Printed entries in citation order, excluding link targets and key names.
items=re.split(r'\\bibitem\{([^}]+)\}',bbl)[1:]
assert len(items)==86
expected=[]
for index,(key,value) in enumerate(zip(items[::2],items[1::2]),1):
    assert '@misc{'+key+',' in bib
    display=re.sub(r'\\href\{[^}]+\}', '',value)
    expected += [str(index)]+nums(display)
assert nums(refs)==expected, (nums(refs),expected)
ordered=[]
for citation in re.findall(r'\\cite\{([^}]+)\}',tex):
    ordered+=citation.split(',')
assert items[::2]==ordered
labels=re.findall(r'\[(\d+(?:–\d+|, \d+)?)\]',body.split('III. THE COHERENT CHANNEL')[0])
cited=[]
for label in labels:
    pair=list(map(int,re.split('–|, ',label)))
    cited+=list(range(pair[0],pair[-1]+1))
assert cited==list(range(1,44))
source=tex.split(r'\begin{document}')[1].split(r'\begin{acknowledgments}')[0]
source=re.split(r'\\section\{',source)
parts=re.split(r'^(?:[IVX]+)\. (?=(?:A )?[A-Z]{2,})',body,flags=re.M)
assert len(parts)==len(source)==18,(len(parts),len(source))
equations={}
for name,block in zip(roman,source[1:]):
    k=0
    for t,eq in re.findall(r'\\begin\{(align|equation)\}(.*?)\\end\{\1\}',block,re.S):
        eq=re.sub(r'\\begin\{cases\}.*?\\end\{cases\}', '', eq,flags=re.S)
        lines=re.split(r'\\\\',eq) if t=='align' else [eq]
        k+=sum(r'\notag' not in line for line in lines)
    equations[name]=k
refs_eq=re.findall(r'\(([IVX]+)\.(\d+)\)',body)
assert set(refs_eq)=={(k,str(i)) for k,n in equations.items() for i in range(1,n+1)},equations
# Match numeric multisets within each section. Floating tables and displayed
# fractions can be extracted in a different order from the TeX source.
authors=[]
for i,(section,s) in enumerate(zip(parts,source)):
    s=re.sub(r'\\(?:label|cite|ref|sect|eqn|eqref|includegraphics)(?:\[[^\]]+\])?\{[^}]*\}','',s)
    s=s.replace(r'\Ce',' C1/3 ').replace('{,}',',')
    # Control sequences for spacing get stripped only at thousands separators.
    s=re.sub(r'(?<=\d)\\,(?=\d\d\d\.)','',s)
    section=re.sub(r'\([IVX]+\.\d+\)','',section)
    if i==2:section=re.sub(r'\[\d+(?:–\d+|, \d+)?\]','',section)
    section=re.sub(r'\b(?:Theorem|Proposition|Lemma|Definition|Remark|FIG\.|Fig\.|Figure)\s+\d+','',section)
    figures={7:'dispersion',9:'pairs',13:'disk'}
    if i in figures:
        labels_txt=read('figures/'+figures[i]+'.txt').strip()
        assert labels_txt in section,figures[i]
        section=section.replace(labels_txt,'')
    a=[w for token in nums(section) for w in normalized(token)]
    s=re.sub(r'\\t?frac(\d)(\d)',r'\1/\2',s)
    b=[t.replace(',','') for t in nums(s)]
    compare(a,b,'section '+str(i))
    authors+=a
print('SOURCE, EQUATIONS, FIGURE LABELS AND REFERENCES PASS',file=sys.stderr)

assert re.findall(r'^(?:Lemma|Proposition|Definition) (\d+) \(',body,re.M)==list('1234567')
assert re.findall(r'^FIG\. (\d+)\.',body,re.M)==list('123')
assert set(re.findall(r'(?:Fig\.|Figure) (\d+)',body))==set('123')
assert set(re.findall(r'(?:Proposition|Lemma|Definition) (\d+)',body))<=set('1234567')
def logfile(f): return read('certificates/'+f+'.log')
runs=[logfile(t) for t in ('arm64','x86-a','x86-b')]
witness,neg,diag,lean=runs[1],runs[2],logfile('diagnostics'),logfile('proofs')
for log in runs:
    for prec in (256,512):
        assert log.split('PASS both precisions')[0].count('bits '+str(prec)+' threads 1')==2
        assert 'scalar checks bits '+str(prec) in log
    for term in ('Khat tail boxes 1571','low GL panels 2996','high GL panels 7181',
        'planes cumulative 1287','active vertices per row [5675, 518, 1510, 0, 0, 0, 682]',
        'Khat certified leaves 257','accepted panels low 1208','accepted panels high 565',
        'count 1306','TOTAL upper [3.479150101417073','independent upper [3.479124448944396',
        'PASS independent bound'):
        assert log.count(term)>=2,term
    assert log.count('residual [')==6
    assert 'PASS both precisions and both implementations' in log
assert 'PASS 352 increments' in witness and 'disk 111' in witness
assert len(re.findall(r'^reading ',witness,re.M))==28
assert len(re.findall(r'^layer \d+ 32 min ',witness,re.M))==11
assert len(re.findall(r'^REJECTED ',neg,re.M))==8
assert 'REJECTED position charge' in neg and 'REJECTED level charge' in neg
assert 'Passed all mark checks' in neg
assert 'PASS 53 theorems' in lean and 'sorryAx' not in lean and 'version 4.37.1,' in lean
names=[]
for f,n in [('Certificate.lean',41),('Entropy.lean',12)]:
    path=root/'code'/f
    assert hashlib.sha256(path.read_bytes()).hexdigest()+'  '+f in lean
    s=path.read_text()
    assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',s)
    lines=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(lines)==n
    names+=lines
axioms=dict(re.findall(r"'Hair\.(\w+)' depends on axioms: \[([^\]]*)\]",lean))
assert len(axioms)==53 and sorted(axioms)==sorted(names)
assert all(set(a.split(', '))<={'propext','Quot.sound','Classical.choice'} for a in axioms.values())
reject=set(re.findall(r'^REJECTED (\w+) at',lean,re.M))
assert len(reject)==21 and reject==set(re.findall(r'^SINGLE REJECTION (\w+)',lean,re.M))
assert 'EXTRA REJECTION entropy_integral' in lean
print('6 + 6 UPPER RUNS, LOWER WITNESS, 53 PROOFS, 21 + 1 AND 8 NEGATIVE CONTROLS PASS',file=sys.stderr)

# Bounds apply to the printed balls. For rounded examples use the precision
# of the displayed number; for one-sided bounds compare the full interval.
def ball(log,label,which=0):
    a,b=re.findall(re.escape(label)+r' \[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',log)[which]
    return D(a)-D(b),D(a)+D(b)
sources={}
def register(key,name):
    sources[key]=name
def approx(log,label,t,which=0,scale=0,mode='nearest'):
    lo,hi=ball(log,label,which)
    u=D(t).scaleb(scale)
    unit=D(1).scaleb(u.as_tuple().exponent)
    ok={'nearest': u-unit/2<=lo<=hi<=u+unit/2,'upper': hi<u,
        'lower': lo>u,'floor':u<=lo<=hi<u+unit}[mode]
    require(ok,(label,t,lo,hi,mode))
    register(t.lstrip('-'),label+' / '+mode)
for log in runs:
    # Exclude trial runs when checking two nominal precisions.
    log=log.split('PASS both precisions')[0]
    for i in range(2):
        for label,t in [('E0 upper','0.914494220'),('Zcost','0.247081061'),
            ('lambda upper','2.317574823'),('intercept','0.914494219'),
            ('normalization','0.247081061'),('envelope','2.317549171'),
            ('low per N','0.001391152'),('low','0.0014'),('high','3.48924'),
            ('finite ceiling','3.49064'),('area','1.004'),('norm','1.0007'),
            ('ratio of endpoints','2.26221'),('independent upper','3.479125'),
            ('TOTAL upper','3.479151'),('grad','183'),('lap','650')]:
            approx(log,label,t,i,mode='upper')
        for label,t in [('TOTAL upper','3.479150101417073'),
            ('independent upper','3.479124448944397'),
            ('uniform information','1.171112904193078269'),
            ('full','1.197645156764198'),('half','0.768326024835864')]:
            approx(log,label,t,i)
        approx(log,'min gap','1.19',i,-10,'lower')
        approx(log,'weak kernel gap','-3.69176666',i,-6)
        approx(log,'GL error','5.922',i,-10,'upper')
        approx(log,'Gauss allowance','1.578',i,-10,'upper')
        approx(log,'baseline','110.3295168',i,mode='floor')
        approx(log,'3.492 reciprocal','0.02348428',i,mode='lower')
        assert ball(log,'finite ceiling',i)[1]<D('3.492')
for a,b,c,t in [('0.914494220','0.247081061','2.317574823','3.479150104'),
                ('0.914494219','0.247081061','2.317549171','3.479124451')]:
    assert D(a)+D(b)+D(c)==D(t)<D('3.479151')
    register(t,'sum of outward allowances')
for u,cut,gain in [('3.492','0.02348428244','31539.33'),('3.479151','0.02374543694','31890.06'),
                   ('4.65461','0.00991631023','13317.58'),('3.768230','0.01868907434','25099.38')]:
    assert (D(u)**-3).quantize(D('1e-11'),rounding=ROUND_FLOOR)==D(cut)
    assert ((D('110.3295168')/D(u))**3).quantize(D('.01'))==D(gain)
    register(u,'clock denominator / scalar runs')
    register(gain,'ratio of reciprocal cubes / nearest')
    register(cut,'reciprocal cube / truncated')
assert D('3.492')*25==D('8.73')*10
register('8.73','threshold times finite denominator')
for label,t in [('disk 111','0.176920693425555305'),('clean','3.6130367768840143'),
                ('mass','24.5364182931480321'),('extra','1.5405649253483208'),('total','5.1536017022323350')]:
    approx(witness,label,t,-1)
approx(witness,'layer 10 32 min','1.47',0,-8)
assert min(D(t) for t in re.findall(r'^layer \d+ 32 min \[([0-9.e-]+)',witness,re.M))==D('1.4678432972627e-8')
for t,mode in [('1.53795','lower'),('1.53795419343387856','lower'),('1.53795419343387857','upper')]:
    approx(witness,'coefficient',t,-1,mode=mode)
for i,triple in enumerate([('1.636847','1.538409','2.117982'),('3.298635','3.009074','3.677243')]):
    for label,t in zip(['MI lower','half','full'],triple):
        approx(diag,label,t,i)
for label,t in [('1/(4*b*w**2)','3.394803145361860'),('pf[j]*log(rr[j])','3.476085029226038')]:
    approx(diag,label,t,-1)
data=json.loads(read('code/params.json'))
for k,val in data.items():
    for t in re.findall(r'"([0-9.]+)"',json.dumps(val)):
        if '.' in t:
            assert t in body,t
            register(t,'params.json / '+k)
for reason,table in [
 ('controls.py / angular probes','113.5 16.25 1.00001 2.5'),
 ('independent.py / uniform mark','0.32459 0.06162'),
 ('certify.py / filter','37.5'),
 ('independent.py / guard disk','38.5'),
 ('witness.py / windows and test directions','0.8 1.3 1.8 0.0005 3.5'),
 ('scalars.py / stereographic bounds','1.4 1.24 0.00032 0.00030 0.77 1.5'),
 ('negative.sh / deliberate changes','0.031131 0.71050697 3.479150'),
 ('version in transcript','4.37.1 0.9.0'),
 ('figure axes','0.2 0.4 0.5')]:
    for t in table.split():register(t,reason)
for t in nums(body):
    for v in normalized(t):
        if '.' in v:require(v in sources,('unclassified decimal',t))
assert '−3.69176666' in body
assert '1.53795 < C1/3 < 3.479151' in body
for k in ('3.479124448944397','1.53795419343387856','31,539.33','31,890.06',
          '0.02348428','3.49064','3.492','1026','4.37.1','0.9.0'):
    assert k in body,k
print('DIRECTED, ROUNDED AND DESIGN VALUES PASS',file=sys.stderr)

# Emit one row for every raw occurrence, including page folios and citation ranges.
# TeX comparisons above are section-local multisets. The row positions below
# make any movement of a value between pages visible on a new extraction.
tags={'1571':'filter boxes','257':'independent leaves','2996':'primary low panels',
      '7181':'primary high panels','1208':'independent low panels','565':'independent high panels',
      '1287':'primary plane count','1306':'independent plane count','1344':'scaled atlas margin',
      '111':'disk sites','352':'positive increments','288':'lower precision',
      '5675':'active vertices','518':'active vertices','1510':'active vertices','682':'active vertices'}
assert D(14)*10**9*D('0.00032')*D('0.00030')==1344
print('ordinal\tpage\tline\traw\tnormalized\tcomparison')
entries=0
section='front'
found=[]
for page_num,page in enumerate(pages,1):
    for line_num,line in enumerate(page.splitlines(),1):
        m=re.match(r'^([IVX]+)\. (?=(?:A )?[A-Z]{2,})',line)
        if m:section=m[1]
        if 'released as research data.' in line:section='references'
        for m in re.finditer(pattern,line):
            t=m[0]
            prefix=line[:m.start()]
            norm=t
            if line_num==1 and page_num!=1:
                assert t==str(page_num)
                why='folio'
            elif section=='references':why='ordered bibliography'
            elif re.search(r'\([IVX]+\.$',prefix):why='equation or cross-reference'
            elif re.search(r'(?:Figure|Fig\.|FIG\.|Lemma|Proposition|Definition)\s+$',prefix):why='numbered figure or statement'
            elif section=='II' and not prefix.endswith(('note ','Eqs. (','and (')) and re.search(r'\[[\d, –]*$',prefix):why='citation sequence'
            else:
                norm=' '.join(normalized(t))
                if t in joined:why='TeX scripts in '+section
                elif '.' in norm:why=sources[norm]
                elif section=='front' and 'Dated:' in line:why='stated date'
                elif section in ('VII','IX','XIII') and any(line in read('figures/'+z+'.txt').splitlines() for z in ('disk','pairs','dispersion')) and line not in ('0','1','2','3','4'):
                    why='figure labels or formula in '+section
                else:why=tags.get(norm,'source integers in '+section)
            entries+=1
            found.append(t)
            print(entries,page_num,line_num,t,norm,why,sep='\t')
assert found==nums(pdf)
print('PASS',entries,'of',len(nums(pdf)),'extracted numeric tokens on',len(pages),'pages',file=sys.stderr)

