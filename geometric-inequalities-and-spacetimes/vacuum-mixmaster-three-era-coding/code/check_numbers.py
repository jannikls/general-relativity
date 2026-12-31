"""Reconcile pdftotext -raw with certificate data, source numbers and generated numbering."""
import sys, re, json, itertools, collections
from pathlib import Path
from fractions import Fraction as Q
import symmetry, curvature
assert not sys.flags.optimize
base=Path(__file__).resolve().parent
a=Path(sys.argv[1])
raw=(a/'raw').read_text()
tex=(a/'manuscript.tex').read_text().split(r'\begin{document}')[1]
aux=(a/'manuscript.aux').read_text()
bib=(a/'manuscript.bbl').read_text()
ledger=json.loads((base/'cert/ledger.json').read_text())[0][2]
trace=(base/'cert/independent.txt').read_text()
def tokens(txt):
    return re.findall(r'\d+(?:\.\d+)*|(?<![IVX])\.\d+',txt)
def clean(t):
    t=re.sub(r'\\(?:bibitem|cite)\{[^}]+\}', '', t)
    t=re.sub(r'\\href\{[^}]+\}', '', t)
    t=re.sub(r'\\addlinespace\[[^]]+\]','',t)
    t=re.sub(r'\\t?frac(\d)(\d)',r'\1/\2',t)
    return t
def check(ok,why):
    if not ok: raise ValueError(why)
def string(q,width):
    return str(q//10**width)+'.'+str(q%10**width).zfill(width)
def exactrow(row):
    check(' '.join(row) in ' '.join(raw.split()),row)
def records():
    auto,scheduled=trace.split('scheduled\n')
    def blocks(t):
        return [v.split('word ')[1:] for v in re.split(r'bits (?:256|512)\n',t)[1:]]
    intervals=blocks(scheduled)[0]
    assert len(intervals)==8
    for (w,u,legs,num,end),text in zip(ledger,intervals):
        d,e,f=map(int,w)
        roots=[list(map(int,t.split())) for t in re.findall(r'^root (.*)',text,re.M)]
        assert len(roots)==len(legs)==d+e+f and text.startswith(w+'\n')
        letters=''.join('xyz'[l[0]] for l in legs)
        walls=letters
        steps=re.search('end '+w+r' (\d+)',text)[1]
        exactrow([w,walls]+[string(v,8) for v in (u,legs[d-1][4],legs[d+e-1][4],legs[-1][3])]+[str(num),steps])
        for j,((b,t,T,x,X),l) in enumerate(zip(roots,legs)):
            assert b==l[0] and T-t==X-x==1 and T<100*l[1] and x>6463948300
            exactrow(([w] if j==0 else [])+[str(j+1),'xyz'[b],string(t,10),string(x,10)]+[string(n,8) for n in l[1:4]])
        floors=symmetry.check(tuple(map(int,w)))
        exactrow([w]+[string(int(v*10**8),8) for v in floors])
    assert sum(x[3] for x in ledger)==9368 and len(ledger)+9368==9376
    assert collections.Counter(l[0] for _,_,ls,_,_ in ledger for l in ls)=={0:16,1:12,2:8}
    assert [int(r[1]) for r in re.findall(r'^end (\d+) \d+ (\d+)',trace,re.M)].count(174)>0
    for pos,t in enumerate([auto,scheduled]):
        for group in blocks(t):
            v={}
            for part in group:
                records=[list(map(int,row.split())) for row in re.findall(r'^sample (.*)',part,re.M)]
                v[part[:3]]=[((x[1],x[2]),(x[9],x[10])) for x in records if len(x)==11]
            assert len(v)==8 and sum(map(len,v.values()))==24
            def gap(A,B):
                return max(0,A[0]-B[1],B[0]-A[1])
            rows=[]
            for w,g in itertools.combinations(v,2):
                j=next(i for i in range(3) if w[i]!=g[i])
                ds=[gap(x[0],y[0]) for x,y in zip(v[w],v[g])]
                rows.append([ds[0],max(ds),gap(v[w][j][1],v[g][j][1]),w,g])
            assert len(rows)==28
            lower=[min(x[i] for x in rows) for i in range(3)]
            assert [x//100 for x in lower]==[3643904,[99652302,99653463][pos],3183398]
            assert min(rows,key=lambda x:x[1])[-2:]==['122','221']
            assert min(rows,key=lambda x:x[2])[-2:]==['112','221']
            assert lower[0]-2*10**5>360000000 and lower[1]-2*10**5>9960000000
    for row in ['.03643904 .03643904','.99652302 .99653463','.03183398 .03183398']:
        exactrow(row.split())
    k=curvature.check()
    assert max(x.r for x in k['1'])<=Q('-.11926070') and min(x.l for x in k['2'])>=Q('-.09058912')
    assert Q('.118')-Q('.092')==Q('.026')
    for u in [Q(21,13),Q(7,5)]:
        row=[str(u)]
        p=[x/(1+u+u*u) for x in [-u,1+u,u*(u+1)]]
        costs=[Q(1)]*3
        for n in range(5):
            i=p.index(min(p))
            dt=-costs[i]/(6*p[i])
            costs=[c+6*dt*q for c,q in zip(costs,p)]
            row.append(str(sorted(costs)[1]))
            assert -6*p[i]>=1
            p=[(-x if j==i else x+2*p[i])/(1+2*p[i]) for j,x in enumerate(p)]
        exactrow(row)
    assert Q(2,3)+Q('3.12')+(25+Q('3.12')**2)/8==Q(121927,15000)
    assert 10000-Q('8.5')*1088==752 and 2*sum(n*2**n for n in range(1,9))==7172
    assert 2*Q(600,10101)/50-Q('.01')==-Q(2567,336700)
    print("All five tables checked against the primary bins, independent trace and exact algebra.")
def plot_points():
    import math
    def coord(x,y):
        return f'({x:.3f},{y:.3f})'
    def symbol(i,x,y):
        if i==0:return r'\fill[navy] '+coord(x,y)+' circle'
        if i==1:return r'\fill[rust] '+coord(x-3,y-3)+' rectangle'
        return coord(x,y+4.4)+'--'+coord(x+4.4,y)
    plots={p.stem:p.read_text() for p in (base/'figures').glob('*.tex')}
    blocks=trace.split('scheduled\n')[1].split('bits 512')[0].split('word ')[1:]
    total=0
    for j,b in enumerate(blocks):
        for slot,t in re.findall(r'^root (\d) (\d+)',b,re.M):
            x=42+391*math.log(int(t)/1e10/6)/math.log(1088/6)
            assert symbol(int(slot),x,175-19*j) in plots['crossings']
            total+=1
        samples=[list(map(int,t.split())) for t in re.findall(r'^sample (.*)',b,re.M)]
        if j in [0,7]:
            for s in samples:
                for k in range(3):
                    x=46+224*(j==7)+172*s[0]/(len(samples)-1)
                    y=43+(s[3+2*k]/1e10+.4)*107
                    assert symbol(k,x,y) in plots['plateaux']
                    total+=1
        for k,s in enumerate(t for t in samples if len(t)==11):
            for i in [0,1]:
                v=s[9 if i else 1]/1e10
                x=49+i*217+(v-(-.15 if i else 1.28))/(.09 if i else 1.54)*168
                code='navy,fill=navy' if b[k]=='1' else 'rust,fill=white'
                assert code+'] '+coord(x,175-19*j-5*k)+' circle' in plots['decoders']
                total+=1
    assert total==117
    print(total,'plotted data markers checked against directed endpoints')
def census():
    labels=dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux))
    cite=dict(re.findall(r'\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
    source=clean(tex)
    printed=tokens(raw)
    expected=tokens(source)+tokens(clean(bib).split(r'\begin{thebibliography}{99}')[1])
    pages=raw.rstrip('\f').split('\f')
    for n,page in enumerate(pages[1:],2):
        assert page.split()[0]==str(n)
        expected.append(str(n))
    expected.extend(cite.values())
    for key in re.findall(r'\\cite\{([^}]*)\}',tex):
        expected.append(cite[key])
    for key in re.findall(r'\\(?:eq)?ref\{([^}]*)\}',tex):
        expected.extend(tokens(labels[key]))
    for section in tex.split(r'\section{')[1:]:
        count=section.count(r'\begin{equation}')
        for aligned in re.findall(r'\\begin\{align\}(.*?)\\end\{align\}',section,re.S):
            count+=1+aligned.count('\\\\')
        expected.extend(str(i) for i in range(1,count+1))
    for group in ['definition|theorem|proposition|remark|lemma|corollary','figure\\*?']:
        expected.extend(str(i+1) for i,_ in enumerate(re.findall(r'\\begin\{(?:'+group+r')\}',tex)))
    for f in (base/'figures').glob('*.tex'):
        for line in f.read_text().splitlines():
            for node in re.findall(r'\\node[^;]*? \{([^;]*)\};',line):
                expected+=tokens(node)
    C=collections.Counter
    # Text extraction sometimes glues a base to a superscript. Permit such
    # splits only for powers present in the typeset source, with multiplicity.
    candidates={}
    for m in re.finditer(r'(?<!\d)(10|4|2|3\.12)\^\{?(\d+)',tex):
        key=''.join(m.groups())
        parts,lim=candidates.get(key,(m.groups(),0))
        assert parts==m.groups()
        candidates[key]=(parts,lim+1)
    if r')^2 10^6' in tex:
        candidates['2106']=(('2','10','6'),1)
    seen=C(printed)
    for k,(parts,lim) in candidates.items():
        copies=seen[k]-C(expected)[k]
        if copies>0:
            assert copies<=lim,(k,lim,copies)
            seen[k]-=copies
            seen.update(parts*copies)
    print(len(printed),len(expected),'PDF tokens and normalized source quantities')
    assert seen==C(expected),(seen-C(expected),C(expected)-seen)
    notes='\n'.join(f.read_text() for f in (base/'notes').glob('*.md'))
    proof=set(tokens(clean(notes)))
    # Separate presentation numbering from mathematical and experimental inputs.
    # The five data tables have already been checked row by row.
    other=re.sub(r'\\begin\{tabular\*?\}.*?\\end\{tabular\*?\}', '', clean(tex), flags=re.S)
    available=set(proof)
    for name in ['cert/ix.cpp','cert/independent.cpp','lean/Mixmaster.lean',
                 'lean/kernel.log','cert/runs.json','algebra.py','identities.py']:
        available.update(tokens((base/name).read_text()))
    available.update(row[0] for row in ledger)
    # Literature identifier and pagination, first-version dates and article date.
    available.update(tokens(clean(bib)+' 259.1 926 31 2026'))
    # Derived margins, exponents, counts and roundings. The decimal versions with
    # a leading zero are checked as rationals below.
    assert 65545==256**2+9 and 2*128**2==32768
    assert 166*Q('2.31')<752 and Q('8.5')*1088==9248
    assert 102+320+270==692 and 320*2==640 and 4**8<10**5
    assert 4800-1101==3699 and 7000-4800-906==1294 and 4800-50==4750
    assert 102+3*49==249
    assert 30*2**300 < 2**324 and 232-70==162 and 10*4*Q(7,2)==140
    assert 2**61==2*2**60
    assert Q(2,3)+2==Q(8,3) and Q(2)+Q(3,8)==Q(19,8) and Q(2)+Q(8,19)==Q(46,19)
    assert Q(46,19)-1==Q(27,19)
    rows=trace.split('bits 256\n')[1].split('bits 512\n')[0]
    totals=sum(int(i) for i in re.findall(r'^end \d+ (\d+)',rows,re.M))
    assert totals==10657
    assert min(int(i) for i in re.findall(r'^end \d+ \d+ (\d+)',trace,re.M))==174
    assert min(int(i) for i in re.findall(r'^root \d+ \d+ \d+ (\d+)',trace,re.M))==6463948389
    assert round(int(re.search(r'^root \d+ (\d+)',trace,re.M)[1])/1e10,7)==7.8558732
    assert round(ledger[0][2][0][1]/1e8,7)==7.8627726
    available.update(tokens('46 48 49 61 70 140 162 166 174 324 640 692 752 1294 2567 3699 4750 7172 9248 9368 9376 10657 15000 32768 65545 121927 336700 .09058912 .11926070 .64639483 .6463948389 7.8558732 7.8627726 .015'))
    assert Q('.007')+Q(1,10**7)+Q(1,10**40)<Q('.008')
    assert Q('.02')+Q(1,10**7)+Q(1,10**40)<Q('.021')
    assert Q('.51')-Q(1,10**40)>Q('.50')
    assert Q('.0364')-Q(2,10**5)>Q('.036')
    assert Q('.9965')-Q(2,10**5)>Q('.996')
    assert Q('.015')<min(Q('1.77')-Q('1.74'),Q('2.37')-Q('2.32'))
    assert Q(6463948389,10**10)-100*Q(1,10**40)>Q('.64639483')
    available.add('.008')
    import hashlib
    for platform,receipt in json.loads((base/'cert/runs.json').read_text()).items():
        v='3.6.0' if platform=='darwin-clang' else '3.0.1'
        assert hashlib.sha256(trace.replace('FLINT 3.0.1','FLINT '+v).encode()).hexdigest()==receipt['independent']['trace']
        available.add(v)
    vals={Q(t) for t in available if t.count('.')<2}
    unknown=[t for t in tokens(other) if t not in available and (t.count('.')>1 or Q(t) not in vals)]
    assert not unknown,unknown
    print('All numerical tokens accounted for. The count includes labels, references and page numbers.')
    print('The source census checks typesetting and coverage. Analytic inequalities still require the proof.')
if __name__=='__main__':
    records()
    plot_points()
    census()
