"""Crosswalk the content stream to typeset sources, numeric inputs, references and page furniture."""
from collections import Counter,defaultdict
import csv, io, json, re, subprocess, sys
from pathlib import Path
from difflib import SequenceMatcher
from functools import lru_cache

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
    require(len(bib)==8 and citations=={k:str(i+1) for i,k in enumerate(bib)},'citation inventory')
    led=json.loads(read('figures/labels.json'))
    def why(v):
        if name=='manuscript.bbl':return 'verified publication fields of '+item
        if line.startswith(r'\date'):return 'manuscript date'
        if re.search(r'\((?:2|3|4|5)\.'+re.escape(v.split('.')[-1])+r'\)',line) and '.' in v:
            return 'cited equation in DSZ or GMS'
        return {
          'manuscript.tex':'DSZ Table 2, signs and joint data in quantities.py, second-1.txt',
          'equation.tex':'DSZ (3.10) through (5.5), exact.py, derive.py, checks-512.txt',
          'regularity.tex':'regular singular analysis, rectangle.hpp, table-512.txt, second-1.txt, rect_grid.txt',
          'shooting.tex':'quantities.py, offsets-512.txt, integrators.jsonl, scan.csv, table-512.txt',
          'crossing.tex':'exact.py, corners.hpp, map, pairs and critical records and second-1.txt',
          'endpoint.tex':'right.hpp, second-1.txt, xing_six.txt, offsets-512.txt',
          'numerical.tex':'boundary.py, profile.csv, fold, family, germ, bisection and restart checks, GMS and DSZ',
          'validation.tex':'series.hpp, solver.hpp, rectangle.hpp, offsets.cpp, analytic.hpp, shooting.hpp',
          'verification.tex':'proof sources, receipt.json, exact.py, literature.tsv, matrix.json'
        }[name]+' (source line below)'
    counter=0
    figcounter=0
    body=[];floats={};out=body;sub=0;ineq=False;eq=0
    matrix=False
    for name,no,line in lines('manuscript.tex'):
        line=re.sub(r'\\hspace\{[^}]+\}|\\label\{[^}]+\}|\\multicolumn\{\d+\}', '',line)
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
            require(digits(extract(fig))==''.join(digits(v[0]) for v in out),fig)
        if line.startswith(r'\caption') and out is not body and out and out[0][1].endswith('.pdf'):
            figcounter+=1
            out.append((str(figcounter),name,no,'figure counter'))
        if line.startswith((r'\bibliographystyle',r'\setlength',r'\renewcommand')):continue
        if line.startswith(r'\section{'):eq=0
        if line.startswith(r'\begin{enumerate}'):sub=0
        if re.match(r'\\begin\{(lemma|proposition|remark)\}',line):
            counter+=1
            out.append((str(counter),name,no,'theorem environment counter'))
        if name in ('verification.tex','validation.tex') and line.startswith(r'\subsection'):
            sub+=1
            out.append((str(sub),name,no,'appendix subsection'))
        if line.startswith(r'\section{'):sub=0
        if re.match(r'\\begin\{(equation|align|gather)\}',line):
            ineq=True
            tagged=False
        if r'\begin{pmatrix}' in line or r'\begin{cases}' in line or r'\begin{aligned}' in line:matrix=True
        if r'\end{pmatrix}' in line or r'\end{cases}' in line or r'\end{aligned}' in line:matrix=False
        if ineq:
            tagged=tagged or r'\nonumber' in line
            end=re.match(r'\\end\{(equation|align|gather)\}',line)
            sep=re.search(r'\\\\',line) if r'\begin{cases}' not in line and r'\begin{pmatrix}' not in line else None
            if end or (sep and not matrix):
                if not tagged:
                    eq+=1
                    line=line[:sep.start() if sep else 0]+r'\numbered{'+str(eq)+'}'+line[sep.start() if sep else 0:]
                tagged=False
                if end:ineq=False
            line=re.sub(r'\\label\{[^}]*\}','',line)


        line=re.sub(r'_(\d|\{[a-z]=-?\d+\}|\{[a-z]\d+\}|\{-\d+\})\^(\d|\{[^{}]*\d[^}]*\})',r'^\2_\1',line)
        line=re.sub(r'\\(?:long)?mapsto',r'\\glyph{mapsto}',line)
        line=re.sub(r'(\\[td]?frac)(\d)(\d)',r'\1{\2}{\3}',line)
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
        if obs_token=='.'+source_token and (x[0][4].endswith('(TeX auxiliary file)') or x[0][4]=='figure counter'):
            obs_token=t
        require(obs_token==source_token,(p,no,col,obs_token,components,x[0][2:]))
        mode='literal or reference'
        if len(components)>1:
            require(len(components)==2 and len({r[2:4] for r in x})==1,(p,no,components))
            fn,ln=x[0][2:4]
            line=json.loads(read('figures/labels.json'))[ln-1][1] if fn.endswith('.pdf') else read(fn).splitlines()[ln-1]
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

if __name__=='__main__':
    d=Path(sys.argv[1]) if len(sys.argv)>1 and not sys.argv[1].startswith('--') else Path('.')
    pdf=d/'manuscript.pdf'
    raw=extract(pdf)
    require(Counter(digits(raw))==Counter(digits(extract(pdf,'-layout'))),'layout differs')
    result=build(raw,read(d/'manuscript.aux'),'--debug' in sys.argv)
    if result:Path('audit/numerals.csv').write_bytes(result)
