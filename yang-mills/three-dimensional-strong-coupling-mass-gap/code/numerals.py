"""Reconcile Poppler numeric tokens with a compiled source tree and write a TSV crosswalk."""
import re,sys,subprocess,csv,difflib,os
from pathlib import Path
from collections import Counter
if not __debug__:raise SystemExit('Enable assertions.')
pattern=re.compile(r'[0-9]+(?:\.[0-9]+)*')
digits=lambda s:re.sub('[^0-9]','',s)
def extract(pdf):
    return subprocess.check_output(['pdftotext','-raw','-enc','UTF-8',pdf,'-']).decode()
def read(name):return Path(name).read_text()
def source(name):
    active=name!='manuscript.tex'
    for i,line in enumerate(read(name).splitlines(),1):
        active=active or line==r'\begin{document}'
        if not active:continue
        if m:=re.match(r'\\input\{(.+?)\}',line):yield from source(m[1]+'.tex')
        elif line.startswith(r'\bibliography{'):yield from source('manuscript.bbl')
        else:yield name,i,line
def collect():
    aux=read('manuscript.aux')
    refs=dict(re.findall(r'^\\newlabel\{(.*?)\}\{\{([^}]*)\}',aux,re.M))
    cites=dict(re.findall(r'^\\bibcite\{(.*?)\}\{\{(\d+)\}',aux,re.M))
    assert len(cites)==16
    labels={'rates':'3 2 0 0.5 1 1.5 2 2.5 0.25 0.5 0.75 1 1.362 1.75 2','graph':'1 0 1 2 3','return':'80 14 14 14 14'}
    body=[];floats=[];dst=body;defs=thm=eq=sub=0;align=False
    def add(s,kind='source'):
        dst.append((str(s),file,ln,kind))
    for file,ln,line in source('manuscript.tex'):
        if line.startswith(r'\begin{thebibliography}'):continue
        if file=='manuscript.bbl':line=re.sub(r'\\href\{[^}]*\}','',line)
        if re.match(r'\\begin\{(table|figure)\}',line):
            dst=[];floats.append(dst)
        if line.startswith((r"\setlength",r"\renewcommand")):continue
        if line.startswith(r'\includegraphics'):
            k=re.search(r'figures/([a-z]+).pdf',line)[1]
            fig='figures/'+k+'.pdf'
            assert pattern.findall(extract(fig))==labels[k].split(),k
            for v in labels[k].split():dst.append((v,fig,1,'plate label'))
            continue
        if line.startswith(r'\section{'):eq=sub=0
        if line.startswith(r'\subsection{') and file in ('slabs.tex','numerics.tex','formal.tex'):
            sub+=1;add(sub,'appendix subsection')
        if line.startswith(r'\begin{definition}'):
            defs+=1;add(defs,'definition counter')
        if re.match(r'\\begin\{(lemma|proposition|corollary|theorem)\}',line):
            thm+=1;add(thm,'theorem counter')
        if line.startswith(r'\begin{align}'):align=True
        if line.startswith(r'\end{align}'):align=False
        if line.startswith(r'\end{equation}') or line.startswith(r'\end{align}') or (align and line.endswith(r'\\') and r'\nonumber' not in line):
            eq+=1;line+=r'\num{'+str(eq)+'}'
        line=re.sub(r'\\one(?![A-Za-z])',r'\\num{1}',line)
        line=re.sub(r'\\label\{(?!fig:)[^}]*\}','',line)
        line=re.sub(r'_(\d|\{[a-z](?:=-?|[-+])\d+\}|\{[0-9]+\})\^(\d|\{[^{}]*\d[^}]*\})',r'^\2_\1',line)
        line=re.sub(r'\\(binom|tfrac|frac)(\d)(\d)',r'\\\1{\2}{\3}',line)
        for m in re.finditer(r'\\(eqn|sect|eqref|ref|label|cite|bibitem|num)\{([^}]+)\}|[0-9]+(?:\.[0-9]+)*',line):
            cmd,key=m[1],m[2]
            if not cmd:add(m[0],'bibliographic detail' if file.endswith('.bbl') else 'literal')
            elif cmd=='num':add(key,'counter or symbol')
            elif cmd in ('cite','bibitem'):
                for v in sorted([cites[s] for s in key.split(',')],key=int):add(v,'bibliography '+key)
            else:
                for v in pattern.findall(refs[key]):add(v,'reference '+key)
        if re.match(r'\\end\{(table|figure)\}',line):dst=body
    assert thm==43 and defs==11
    return body,floats
def expand(seq):
    return [(v,*row,j) for j,row in enumerate(seq) for v in digits(row[0])]
def check(pdf):
    body,floats=collect()
    raw=extract(pdf)
    flat=digits(raw);tags=[None]*len(flat)
    i=0;tokens=[]
    for p,s in enumerate(raw.rstrip('\f').split('\f'),1):
        if p>1:
            assert pattern.findall(s.splitlines()[0])==[str(p)]
            tags[i:i+len(str(p))]=expand([(str(p),'PDF',p,'page number')])
        for no,l in enumerate(s.splitlines(),1):
            for m in pattern.finditer(l):
                n=len(digits(m[0]))
                tokens.append((p,no,m.start()+1,m[0],i,n))
                i+=n
    assert i==len(flat)
    for group in floats:
        items=expand(group);key=''.join(x[0] for x in items)
        if group[0][1].startswith('figures/'):
            heading={'graph':'(a) One plaquette','rates':'Common lower bound','return':'(a) Ordinary return'}[Path(group[0][1]).stem]
            assert raw.count(heading)==1
            start=len(digits(raw[:raw.index(heading)]))
            assert flat[start:start+len(items)]==key
        else:
            assert flat.count(key)==1
            start=flat.index(key)
        assert not any(tags[start:start+len(items)])
        tags[start:start+len(items)]=items
    pos=[i for i,t in enumerate(tags) if not t]
    obs=''.join(flat[i] for i in pos)
    stream=expand(body);expect=''.join(s[0] for s in stream)
    if expect!=obs:
        print(len(expect),len(obs),Counter(expect)-Counter(obs),Counter(obs)-Counter(expect),file=sys.stderr)
        for k,a,b,c,d in difflib.SequenceMatcher(None,expect,obs,autojunk=False).get_opcodes():
            if k!='equal':print(k,expect[a:b],obs[c:d],stream[a][2:4] if a<len(stream) else 'end',expect[a-7:b+7],obs[c-7:d+7],file=sys.stderr)
        raise ValueError('digit reconciliation')
    for j,item in zip(pos,stream,strict=True):tags[j]=item
    assert ''.join(t[0] for t in tags)==flat
    w=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    w.writerow(['page','line','column','pdf_token','source_tokens','source_locations','role'])
    joins=0
    for p,l,c,v,i,n in tokens:
        group=tags[i:i+n]
        pieces=list({(t[2],t[3],t[5]):t[1] for t in group}.values())
        assert v==''.join(pieces),(p,v,pieces,group[0])
        if len(pieces)>1:joins+=1
        w.writerow([p,l,c,v,' '.join(pieces),' | '.join(dict.fromkeys(f'{t[2]}:{t[3]}' for t in group)),' | '.join(dict.fromkeys(t[4] for t in group))])
    print(f'PASS {len(tokens)}/{len(tokens)} tokens and {len(tags)}/{len(tags)} digits, {joins} joined tokens',file=sys.stderr)
if __name__=='__main__':
    os.chdir(sys.argv[1])
    check('manuscript.pdf')
