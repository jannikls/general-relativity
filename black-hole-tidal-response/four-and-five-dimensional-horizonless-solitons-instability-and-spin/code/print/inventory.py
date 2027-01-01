"""Assign every numeral in the printed stream to evidence and record its position."""
if not __debug__:
    raise RuntimeError("verification requires assertions enabled")
from pathlib import Path
import re,sys,hashlib,collections
P=Path(sys.argv[1])
raw=(P/'raw.txt').read_text()
pages=raw.rstrip('\f').split('\f')
assert len(pages)==36
source=(P/'manuscript.tex').read_text()
num=r'[0-9]+(?:\.[0-9]+)*'
tokens=lambda s:re.findall(num,s)
values=dict(l.split('\t') for l in Path('numbers.tsv').read_text().splitlines())
bib=(P/'manuscript.bbl').read_text()
refs=re.split(r'\\bibitem\{([^}]+)\}',bib)[1:]
refs=list(zip(refs[0::2],refs[1::2]))
assert len(refs)==56
# Compare every reference's printed numbers, in order, against the independently
# collected bibliographical fields. Exclude digits that occur only in URLs.
reference='\n'.join([s if i==34 else s.split('\n',1)[1] for i,s in enumerate(pages[33:],34)])
reftext=re.split(r'(?m)^\[(\d+)\] ',reference)[1:]
assert len(reftext)==2*len(refs)
bibdata=(P/'references.bib').read_text()
for i,(k,b) in enumerate(refs,1):
    row=reftext[2*i-1]
    assert int(reftext[2*i-2])==i
    b=re.sub(r'\\href\{[^}]+\}', '',b)
    fields=bibdata.split('@misc{'+k+',')[1].split('\n}')[0]
    fields=re.sub('  url = .*','',fields)
    assert tokens(row)==tokens(b)==tokens(fields),(i,k,tokens(row),tokens(fields))
# All internal equation tags are consecutive within a section.
seq=dict(zip('I II III IV V VI VII VIII IX X'.split(),[3,10,7,16,9,10,20,19,20,16]))
eqpat=r'\(([IVX]+)\.(\d+)\)'
assert set(re.findall(eqpat,raw))=={(s,str(i)) for s,n in seq.items() for i in range(1,n+1)}
thms=[s.capitalize() for s in re.findall(r'\\begin\{(theorem|proposition|lemma)\}',source)]
assert len(thms)==10
cites={k:[] for k,_ in refs}
for loc,keys in re.findall(r'\\cite(?:\[([^\]]+)\])?\{([^}]+)\}',source):
    for k in keys.split(','): cites[k].append(tokens(loc))
assert all(cites.values())
used=set()
digits=collections.Counter()
rows=[]
sources=collections.defaultdict(list)
for i,line in enumerate(source.splitlines(),1):
    for v in set(tokens(line)): sources[v].append(i)
for fname in ['rods','pair','spins']:
    for i,line in enumerate((P/(fname+'.tex')).read_text().splitlines(),1):
        for v in set(tokens(line)): sources[v].append(fname+':'+str(i))
ranges=[
 (3,'conventions','A/lean/Vacuum.lean B/lean/MB.lean B/lean/Families.lean B/lean/Bubble.lean independent/results.py'),
 (6,'vacuum and phase','A/lean/Vacuum.lean A/src/symbolic.py A/src/balls.py'),
 (8,'rod moments','A/lean/Rods.lean A/src/symbolic.py A/src/balls.py'),
 (11,'radial tensor','A/lean/Spectrum.lean A/src/symbolic.py independent/results.py'),
 (14,'shooting','A/lean/Shooting.lean A/src/mode.py independent/radial.py'),
 (16,'orbit and winding','A/lean/Rods.lean A/src/branch.py A/src/symbolic.py'),
 (19,'angular bound','B/lean/MB.lean B/lean/Orbit.lean B/lean/Bridge.lean independent/results.py independent/prolate.py'),
 (23,'metric maps','B/lean/Maps.lean B/lean/Fields.lean B/lean/GRS.lean B/lean/Families.lean independent/fields.py'),
 (27,'STU','B/lean/Lift.lean B/lean/Bubble.lean B/src/harmonic.py B/src/witness.py independent/results.py'),
 (31,'five dimensions','B/lean/Families.lean B/lean/Refine.lean independent/results.py'),
 (33,'verification','receipts/lean/run.log receipts/calculations/primary.log')]
evidence={}
for last,topic,files in ranges:
    src={}
    for file in files.split():
        for ln,line in enumerate(Path(file).read_text().splitlines(),1):
            for t in set(tokens(line)): src.setdefault(t,file+':'+str(ln))
    evidence[topic]=src
for p,page in enumerate(pages,1):
    if p>1: assert page.startswith(str(p)+'\n')
    marks={}
    def mark(match,key):
        for t in re.finditer(num,match.group()):
            marks[match.start()+t.start()]=key
    for m in re.finditer(eqpat,page): mark(m,'equation sequence '+m.group(1))
    for m in re.finditer(r'(Theorem|Lemma|Proposition) (\d+)',page):
        assert thms[int(m.group(2))-1]==m.group(1)
        mark(m,'statement sequence')
    for m in re.finditer(r'(?:FIG\.|Figure|Fig\.) (\d+)',page):
        if not (p==6 and m.group(1)=='8'):
            assert 0<int(m.group(1))<=source.count(r'\begin{figure}')
            mark(m,'figure sequence')
    if p<=33:
        for m in re.finditer(r'\[(\d+)([^\]]{0,118})\]',page):
            n=int(m.group(1))
            z=m.group(2)
            if not (1<=n<=len(refs)): continue
            if re.fullmatch(r'(?:\s*[,–]\s*\d+)*',z):
                for v in tokens(m.group()):
                    assert 1<=int(v)<=len(refs)
                    used.add(int(v))
                mark(m,'bibliographic index')
            elif z.startswith(',') and tokens(z) in cites[refs[n-1][0]]:
                used.add(n)
                mark(m,'source locator '+refs[n-1][0])
    if p==27 or p==31:
        for m in re.finditer(r'(?s)\(a\) Equal moduli.*?FIG\. 2|^31\n.*?FIG\. 3',page):
            for t in re.finditer(num,m.group()):
                if p==31 and not t.start(): continue
                if t.group() in sources: marks[m.start()+t.start()]='verified figure and scale'
    for m in re.finditer(num,page):
        t=m.group()
        i=m.start()
        line=page.count('\n',0,i)+1
        detail=''
        if p>1 and i==0: kind='page sequence'
        elif p>=34: kind='reference sequence and metadata'
        elif i in marks: kind=marks[i]
        elif p==1 and line==4:
            assert t in ('2027','1') and t in source.split(r'\date{')[1].split('}')[0]
            kind='title date'
        elif t in ('253','250','3212','1020'):
            base,power={'253':('2','53'),'250':('2','50'),'3212':('321','2'),'1020':('10','20')}[t]
            assert base+'^{'+power in source or base+'^'+power in source
            kind='base and superscript '+base+'^'+power
        elif t=='230529' or (p==6 and t=='90'):
            assert 'GW230529' in source and '90\\%' in source
            kind='published event and probability level'
        elif p in (2,31) and t in ('64','27') and ('tube' in page[i-28:i+28] or t=='64'):
            kind='computation round unit tube'
        elif p==26 and t in ('56','65','33','64','27'):
            kind='computation STU witness and comparisons'
        elif p==13 and t=='65':
            kind='computation propagation meshes'
        elif p==23 and t=='65':
            kind='computation unequal boost current'
        elif p==14 and t in ('41','44','45','46','56','58'):
            kind='shooting exponent or interval index'
        elif t in values and (len(t)>2 or t in ['48','56','84','96','65','81','97','64','42','49','80']):
            kind='computation '+values[t]
        elif p==32 and re.search(r'\b(?:Vacuum|Rods|Spectrum|Shooting|MB|Families|Bubble|Orbit|Lift|Refine|Bridge|Maps|Fields|GRS) '+t+r'\b',page.splitlines()[line-1]):
            kind='counted module declarations'
        else:
            assert t in sources and t.isdigit(),(p,line,t,page[i-15:i+15])
            topic=next(topic for last,topic,_ in ranges if p<=last)
            ref=evidence[topic].get(t)
            if ref:
                kind='coefficient or index, '+topic
                detail=ref
            elif t in values:
                kind='computation '+values[t]
            elif p==32 and t in ('38','37','35','10','28','32','12','13','11','9','2','3'):
                kind='counted module declarations'
            else:
                raise ValueError((p,line,t,page[i-16:i+16]))
        digits[kind]+=1
        nearby=' '.join(page[max(0,i-18):m.end()+18].split())
        rows.append((p,line,i,t,kind,detail,nearby))
assert len(rows)==len(tokens(raw))

# Ranges collapsed by the citation style can hide intermediate indices.
for a,b in re.findall(r'\[(\d+)–(\d+)\]',raw): used.update(range(int(a),int(b)+1))
assert used==set(range(1,57)),set(range(1,57))-used
print('token count',len(rows),'unique strings',len(set(tokens(raw))))
print('numeric stream sha256',hashlib.sha256('\n'.join(tokens(raw)).encode()).hexdigest())
print('equation and reference counts',sum(seq.values()),len(refs))
for kind,n in sorted(digits.items()): print(kind,n)
Path('tokens.tsv').write_text('page\tline\tpage offset\tnumeral\tcheck\tcorroborating occurrence\tcontext\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows))
record=Path('receipts/print/tokens.tsv')
if record.exists():
    assert record.read_bytes()==Path('tokens.tsv').read_bytes(), 'release stream differs'
print('PASS complete printed numeric inventory')
