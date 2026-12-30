"""Crosswalk the content stream to typeset sources, numeric inputs, references and page furniture."""
from collections import Counter,defaultdict
import csv, io, json, re, subprocess, sys
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parent

token=re.compile(r'[0-9]+(?:\.[0-9]+)*')
digits=lambda s:re.sub('[^0-9]','',s)
read=lambda name:Path(name).read_text()
def require(ok,detail):
    if not ok: raise ValueError(detail)
def extract(path,order='-raw'):
    return subprocess.check_output(['pdftotext',order,'-enc','UTF-8',str(path),'-']).decode()

def lines(name):
    active=name!='manuscript.tex'
    for no,l in enumerate(read(name).splitlines(),1):
        if l==r'\begin{document}':active=True
        if not active:continue
        if m:=re.fullmatch(r'\\input\{([^}]+)\}',l):yield from lines(m[1]+'.tex')
        elif l.startswith(r'\bibliography{'):yield from lines('manuscript.bbl')
        else:yield name,no,l

def expected(aux,raw):
    labs=dict(re.findall(r'(?m)^\\newlabel\{([^}]+)\}\{\{[{]?([^}]+)\}',aux))
    citations=dict(re.findall(r'(?m)^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
    bib=re.findall(r'\\bibitem\{(.*?)\}',read('manuscript.bbl'))
    require(len(bib)==18 and citations=={k:str(i+1) for i,k in enumerate(bib)},'citation inventory')
    led=json.loads((ROOT/'figures/labels.json').read_text())
    def why(v):
        if name=='manuscript.bbl':return 'verified arXiv metadata, '+item
        if line.startswith(r'\date'):return 'manuscript date'
        if name=='verification.tex':return 'module inventories, arithmetic settings and archived checks'
        if name=='results.tex' and 'arXiv' in line:return 'magnetic exterior, concluding page'
        if name=='results.tex' and 'McMaken' in line:return 'prior equations and ordinary Kerr comparison'
        return {
         'manuscript.tex':'statement of affine limit',
         'results.tex':'tables and theorem constants in verify.py or state definitions',
         'geometry.tex':'proofs/rotation/GEOMETRY.md and proofs/optics/LAWS.md',
         'state.tex':'proofs/rotation/SPECTRUM.md, LOCAL.md and bank identities',
         'comparison.tex':'proofs/rotation/LOCAL.md and collar tests in bands.cpp',
         'bands.tex':'proofs/rotation/BANDS.md, diagonal extension and bands.cpp',
         'spherical.tex':'sphere.cpp, bounds.hpp and optics/scatter.hpp, proofs/sphere',
         'flat.tex':'proofs/rotation/ULTRAFLAT.md and rotating exterior calculation',
         'scaling.tex':'proofs/optics/SCALING.md and FINITE_FLOOR.md, scales.hpp, bulk.hpp',
         'clock.tex':'local.hpp, rational endpoint tests, proofs/optics/LAWS.md',
         'interpretation.tex':'exploratory transcription or limiting Weber equation, DLMF'
        }[name]
    body=[];floats={};out=body;sub=0;ineq=False;eq=0
    matrix=False
    for name,no,line in lines('manuscript.tex'):
        line=re.sub(r'\\href\{[^}]+\}', '',line)
        line=re.sub(r'\\multicolumn\{\d+\}\{.\}', '',line)
        line=re.sub(r'\\cmidrule\(\w+\)\{[^}]+\}', '',line)
        line=line.replace(r'\\[5pt]',r'\\')
        line=re.sub(r'\\(?:tfrac|frac)(\d)(?=\D)',r'\\frac{\1}',line)

        if name=='manuscript.bbl':
            if line.startswith(r'\begin{thebibliography}'):continue
            if m:=re.match(r'\\bibitem\{(.*?)\}',line):item=m[1]
            line=re.sub(r'\\href\{[^}]*\}','',line)
        if re.match(r'\\begin\{(figure|table)\}',line):
            out=[];floats[name+str(no)]=out
        if m:=re.search(r'\\includegraphics.*\{figures/([a-z]+).pdf\}',line):
            fig='figures/'+m[1]+'.pdf'
            for i,(plate,t,origin) in enumerate(led,1):
                if plate==m[1]:
                    for v in token.findall(t):out.append((v,fig,i,origin))
            if m[1]=='rates':
                pos=next(i for i,row in enumerate(out) if row[3]=='analytic rates')
                out[pos:pos]=[(s,fig,0,'log scale, vertical axis') for s in ('10','1')]
            if m[1]=='profile':out.append(('2',fig,0,'vertical axis'))
            require(digits(extract(fig))==''.join(digits(v[0]) for v in out),(fig,out,digits(extract(fig))))
        if line.startswith((r'\bibliographystyle',r'\setlength',r'\renewcommand')):continue
        if line.startswith(r'\section{'):eq=0
        if line.startswith(r'\begin{enumerate}'):sub=0
        if line.startswith(r'\item'):
            sub+=1
            out.append((str(sub),name,no,'enumerated local hypothesis'))
        if name=='verification.tex' and line.startswith(r'\subsection'):
            sub+=1
            out.append((str(sub),name,no,'appendix subsection'))
        if line.startswith(r'\section{'):sub=0
        if re.match(r'\\begin\{(equation|align|gather)\}',line):
            ineq=True
            tagged=False
        if r'\begin{pmatrix}' in line:matrix=True
        if r'\end{pmatrix}' in line:matrix=False
        if ineq:
            tagged=tagged or r'\nonumber' in line
            end=re.match(r'\\end\{(equation|align|gather)\}',line)
            sep=None
            if end or (sep and not matrix):
                if not tagged:
                    eq+=1
                    line=line[:sep.start() if sep else 0]+r'\numbered{'+str(eq)+'}'+line[sep.start() if sep else 0:]
                tagged=False
                if end:ineq=False
            line=re.sub(r'\\label\{[^}]*\}','',line)
        line=line.replace(r'c_{j+1}^2',r'c^2_{j+1}')
        line=line.replace(r'\meas',r'\frac{1}{16\pi^2 r_-}')
        line=re.sub(r'_(\d|\{[a-z]=-?\d+\}|\{[a-z]\d+\}|\{-\d+\})\^(\d|\{[^{}]*\d[^}]*\})',r'^\2_\1',line)
        line=re.sub(r'\\(?:long)?mapsto',r'\\glyph{mapsto}',line)
        line=re.sub(r'(\\[td]?frac)(\d)(\d)',r'\1{\2}{\3}',line)
        if line.startswith(r'\begin{figure}'):continue
        ns=tuple(token.findall(re.sub(r'\\(?:eqref|ref|label|cite)\{[^}]*\}', '',line)))
        for m in re.finditer(r'\\(label|eqref|ref|cite|bibitem|glyph|numbered|tag)\{([^}]+)\}|[0-9]+(?:\.[0-9]+)*',line):
            if m[1]:
                kind,key=m[1],m[2]
                if kind=='numbered':
                    out.append((key,name,no,'sectional equation counter (TeX auxiliary file)'));continue
                if kind=='glyph':
                    out.append(('7',name,no,'mapsto bar extracted as 7 by Poppler'));continue
                if kind in ('cite','bibitem'):
                    vals=sorted([citations[k] for k in key.split(',')],key=int)
                    if len(vals)>=3 and int(vals[-1])-int(vals[0])+1==len(vals):vals=[vals[0],vals[-1]]
                elif kind=='tag':
                    require(labs['eq:'+key]==key,key);vals=token.findall(key)
                else:vals=token.findall(labs[key])
                for v in vals:out.append((v,name,no,kind+' '+key+' (TeX auxiliary file)'))
            else:
                dot='.' if m.start() and line[m.start()-1]=='.' else ''
                out.append((dot+m[0],name,no,why(m[0])))
        if re.match(r'\\end\{(figure|table)\}',line):out=body
    return body,floats

def expanded(seq):
    return [(v,*row,i) for i,row in enumerate(seq) for v in digits(row[0])]
def build(raw,aux,debug=False):
    body,fl=expected(aux,raw)
    # Locate entire float digit sequences and page headers independently of their pagination.
    tags=[None]*len(digits(raw)); positions=[];i=0
    for p,s in enumerate(raw.rstrip('\f').split('\f'),1):
        if p>1:
            head=s.splitlines()[0]
            require(token.findall(head)==[str(p)],head)
            tags[i:i+len(str(p))]=expanded([(str(p),'PDF',p,'page number')])
        for no,l in enumerate(s.splitlines(),1):
            for m in token.finditer(l):
                n=len(digits(m[0]))
                positions.append((p,no,m.start()+1,m[0],i,n))
                i+=n
    require(i==len(tags),'unread digit')
    flat=digits(raw)
    for key,rows in fl.items():
        items=expanded(rows)
        sub=''.join(v[0] for v in items)
        if debug and flat.count(sub)!=1:
            pos=flat.find(sub[:32])
            print('float issue',key,sub, flat[pos:pos+len(sub)])
            continue
        require(flat.count(sub)==1,('float sequence',key))
        pos=flat.index(sub)
        require(not any(tags[pos:pos+len(sub)]),key)
        tags[pos:pos+len(sub)]=items
    remaining=[i for i,t in enumerate(tags) if not t]
    obs=''.join(flat[i] for i in remaining);src=expanded(body)
    exp=''.join(t[0] for t in src)
    if debug:
        import difflib
        print('expected',len(exp),'obs',len(obs),'difference',Counter(exp)-Counter(obs),Counter(obs)-Counter(exp))
        for kind,a,b,c,d in difflib.SequenceMatcher(None,exp,obs,autojunk=False).get_opcodes():
            if kind!='equal':print(kind,a,exp[a:b][:50],'/',obs[c:d][:50],src[a][2:4] if a<len(src) else 'END',exp[a-9:b+9],obs[c-9:d+9])
        return
    require(exp==obs,'numeral stream disagrees with source')
    for i,t in zip(remaining,src,strict=True):tags[i]=t
    require(''.join(t[0] for t in tags)==flat,'non-bijective PDF digit audit')
    f=io.StringIO();w=csv.writer(f,lineterminator='\n')
    w.writerow(['page','line','column','pdf_token','source_numerals','source_locations','evidence','rendering'])
    joins=0
    pages=[page.splitlines() for page in raw.split('\f')]
    for p,no,col,t,i,n in positions:
        x=tags[i:i+n]
        components=list({r[5]:r[1] for r in x}.values())
        source_token=''.join(components)
        obs_token=('.' if col>1 and pages[p-1][no-1][col-2]=='.' else '')+t
        if obs_token=='.'+source_token and x[0][4].endswith('(TeX auxiliary file)'):
            obs_token=t
        require(obs_token==source_token,(p,no,col,obs_token,components,x[0][2:]))
        mode='literal or reference'
        if len(components)>1:
            require(len(components)==2 and len({r[2:4] for r in x})==1,(p,no,components))
            fn,ln=x[0][2:4]
            line=json.loads((ROOT/'figures/labels.json').read_text())[ln-1][1] if fn.endswith('.pdf') else read(fn).splitlines()[ln-1]
            base,pow=components
            if base+r'\,'+pow in line:
                mode='digit grouping by a thin space'
            else:
                exp=re.search(re.escape(base)+r'\^(?:\{('+re.escape(pow)+r'(?![\d.])[^{}]*)\}|('+re.escape(pow)+r')\b)',line)
                require(exp,(p,no,line,components))
                joins+=1
                mode=exp[0]+' (PDF joins superscript)'
        w.writerow([p,no,col-(len(obs_token)-len(t)),obs_token,' '.join(components),
          ' | '.join(dict.fromkeys(f'{r[2]}:{r[3]}' for r in x)), ' | '.join(dict.fromkeys(r[4] for r in x)),mode])
    print(f'PASS {len(positions)}/{len(positions)} PDF numeric tokens, {len(tags)}/{len(tags)} digits, content order, exact coverage')
    print(f'PASS all numeric token boundaries and decimal points after resolving TeX fractions and {joins} joined superscripts')
    return f.getvalue().encode()


def tables():
    from fractions import Fraction as Q
    def rows(name,n):
        return [s.replace('$','').strip('\\').strip() for s in read(name+'.tex').split(r'\midrule')[n].split(r'\bottomrule')[0].strip().splitlines()]
    def decode(s):
        return [Q(t) for t in re.findall(r'\d+(?:\.\d+)?(?:e-\d+)?',re.sub(r'\\,10\^\{(-\d+)\}',r'e\1',s))]
    s=rows('results',1)
    r=rows('results',2)
    j=rows('clock',1)
    u=rows('interpretation',1)
    from os import getcwd,chdir
    paper=getcwd()
    import verify as v
    sphere=v.sphere(read('checks/sphere.txt'))
    optics=v.optics(read('checks/optics.txt'))
    rotation=v.rotation(read('checks/rotation.txt'))
    for sr,op,rt in zip(sphere,optics,rotation,strict=True):
        for d,row in zip((4,8),s,strict=True):
            tag='IE'+str(d)+'.'
            b,lo,hi,x,y,tail,X,Y=decode(row)
            c=Q(3,d+8)
            a=op['FLUX',d][0]
            require(b==d and lo/10**6<a[0]<=a[1]<hi/10**6,'printed monopole')
            require(x<sr[tag+'lower'][0] and sr[tag+'upper'][1]<y and sr[tag+'smallTail'][1]<tail,'printed band enclosures')
            require(X<4*a[0]/c**2 and sr[tag+'upper'][1]+4*(a[1]-sr[tag+'monoUpper'][0])/c**2<Y,'replacement')
        for spin,row in zip(v.floors,r,strict=True):
            x,*a=decode(row)
            require(x==Q(spin,100) and list(map(Q,v.floors[spin]))==a,'printed floors')
        for p,row in enumerate(j,2):
            b,root,time=decode(row)
            J,V=op['ROOT',p][:2]
            require(p==b and J==(root,root+Q('1e-46')) and v.inside(V,time-Q('5e-10'),time+Q('5e-10')),'printed clocks')
        require(len(j)==5,'root count')
    require([decode(row) for row in u]==[decode(row) for row in read('checks/exploratory_uncertified.tsv').splitlines()[1:]],'floating-point transcription')
    refs=list(csv.DictReader(Path('checks/references.tsv').open(),delimiter='\t'))
    chdir(paper)
    require(len(refs)==18 and {q['url'] for q in refs}==set(re.findall(r'\\href\{([^}]+)\}',read('manuscript.bbl'))),'citation URLs')
    print('PASS printed enclosures against both sets of interval endpoints, exploratory transcription and 18 reference links')


if __name__=='__main__':
    require(len(sys.argv)==2,'supply the directory with the built paper, source and auxiliaries')
    os.chdir(sys.argv[1])
    raw=extract('manuscript.pdf')
    require(Counter(digits(raw))==Counter(digits(extract('manuscript.pdf','-layout'))),'layout differs')
    result=build(raw,read('manuscript.aux'))
    require(result==(ROOT/'checks/numerals.csv').read_bytes(),'numeral records changed')
    print('PASS exact crosswalk')
    tables()
