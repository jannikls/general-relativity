"""Crosswalk the PDF content-order digits to checked inputs, references and page furniture."""
from collections import Counter
import csv,io,json,re,subprocess
from typeset import ROOT,require

files='manuscript.tex separation.tex currents.tex degree.tex kernel.tex comparison.tex corners.tex products.tex anchors.tex formal.tex'.split()
token=re.compile(r'[0-9]+(?:\.[0-9]+)*')
digits=lambda s:re.sub('[^0-9]','',s)
read=lambda name:(ROOT/name).read_text()
def extract(path,order='-raw'):
    return subprocess.check_output(['pdftotext',order,'-enc','UTF-8',str(path),'-']).decode()


# Checked fields in printed order. A DOI in a link destination is invisible.
bib={
'Teukolsky':'185 635 647 1973','Padhi':'24146364 1 11 2026','PadhiCode':'18 2026',
'CT':'2021 2105.13329','HIZ':'2026 2608.02259','Hintz':'2026 2608.25868 2','GG':'2026 2612.02455',
'Perreault':'2 25620916 1.0.1 2026','PD':'98 98 127 1976','HPV':'2025 2508.06620 1',
'HV':'220 1 206 2018 1606.04014','MN':'2021 2103.10802','BGL':'2025 2510.07712',
'Araneda':'2016 1610.00736','TDC':'2019 1910.02854','KZ':'2004 06 037 0402080',
'YUF':'81 044005 2010','Tattersall':'98 104013 2018 1808.10758'}
def reason(name,line,v,sec):
    if line.startswith(r'\date'):return 'release date'
    if name=='anchors.tex':
        if 'metric identities' in sec: return 'checks/kernel and checks/replay.log 162-187, 252-265'
        if 'interval' in sec:return 'checks/cover and checks/replay.log 213-265'
        return 'checks/anchors.py and checks/replay.log 194-211'
    if name=='comparison.tex':return 'Padhi, Zenodo 24146364, comparison and formulas'
    if name=='formal.tex':return 'lean/check_evidence.py and lean/evidence'
    if name=='currents.tex' and 'coefficient' in line:return 'checks/modes/reexpand.py and checks/modes/tables.py'
    if name=='currents.tex' and '&' in line and 'P_' in line:return 'checks/modes/alternative.py and checks/replay.log 4-8'
    if name=='manuscript.tex' and ('2026' in line or 'Perreault' in line):return 'literature metadata and cited article'
    if name=='kernel.tex' and 'HPV' in line:return 'arXiv 2508.06620v1 and convention calculation'
    return 'analytic source | '+sec

def expected(aux,raw):
    labs=dict(re.findall(r'(?m)^\\newlabel\{([^}]+)\}\{\{([^}]+)\}',aux))
    citations=dict(re.findall(r'(?m)^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux))
    require(citations=={k:str(i+1) for i,k in enumerate(bib)},'citation inventory')
    led=json.loads(read('figures/labels.json'))
    body=[]; floats={}; out=body
    for name in files:
        sec='front matter'; sub=0; eq=0
        lines=read(name).splitlines()
        for no,line in enumerate(lines,1):
            if name==files[0] and no<=lines.index(r'\begin{document}')+1:continue
            if line.startswith(r'\section{'):sec=line[9:].split('}')[0];sub=eq=0
            if line.startswith(r'\subsection{'):
                sec=line[12:].split('}')[0];sub+=1
                if name in files[5:]:out.append((str(sub),name,no,'appendix subsection'))


            if line.startswith(r'\begin{figure}'):out=[];floats[name+str(no)]=out
            if m:=re.search(r'\\includegraphics.*\{figures/([a-z]+).pdf\}',line):
                for i,label in enumerate(led[m[1]]['labels'],1):
                    for v in label['numbers']:out.append((v,m[1]+'.pdf',i,label['source']))
                continue
            # TeX may consume a subscript in the source before printing a superscript.
            if re.match(r'\\begin\{(equation|align)\}',line):eq+=1;tag=None
            line=re.sub(r'_(\d|\{[a-zA-Z\\_=]*\d\*?\})\^(\d|\{j-1\}|\{-?\d[^}]*\})',r'^\2_\1',line)
            line=re.sub(r'\\(?:long)?mapsto',r'\\glyph{mapsto}',line)
            line=re.sub(r'\\cite\[([^\]]*)\]\{([A-Za-z]+)\}',r'\\cite{\2} \1',line)
            if r'\caption{' in line:
                key=re.search(r'\\label\{([^}]+)\}',line)[1]
                line=r'\label{'+key+'}'+line.split(r'\label')[0]
            for m in re.finditer(r'\\(label|eqref|ref|cite|glyph)\{([^}]+)\}|[0-9]+(?:\.[0-9]+)*',line):
                if m[1]:
                    kind,key=m[1],m[2]
                    if kind=='glyph':
                        out.append(('7',name,no,'mapsto bar extracted as 7 by Poppler'))
                        continue
                    if kind=='label' and key.startswith('eq:'):

                        require(labs[key].endswith('.'+str(eq)),(key,eq))
                        tag=key

                        continue
                    if kind=='cite':
                        vals=[citations[k] for k in key.split(',')]
                        if len(vals)>=3:vals=vals[:1]+vals[-1:]
                    else: vals=token.findall(labs[key])
                    for v in vals:out.append((v,name,no,kind+' '+key+' (TeX auxiliary file)'))
                    continue
                v=m[0]
                out.append((v,name,no,reason(name,line,v,sec)))
            if line.startswith(r'\end{equation}'):
                require(tag,(name,no))
                out.append((str(eq),name,no,'section equation counter '+(tag or sec)))
            if line.startswith(r'\end{figure}'):out=body
    for i,(k,vals) in enumerate(bib.items(),1):
        start=read('references.bib').splitlines()
        no=next(j for j,l in enumerate(start,1) if l.startswith('@') and '{'+k+',' in l)
        for v in [str(i),*vals.split()]:body.append((v,'references.bib',no,'bibliographic fields '+k))
    return body,floats

def expanded(seq):
    return [(v,*row) for row in seq for v in digits(row[0])]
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
        if debug and flat.count(sub)!=1: print('float issue',key,sub);continue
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
            if kind!='equal':print(kind,a,exp[a:b][:90],'/',obs[c:d][:90],src[max(0,a-1):a+2])
        return
    require(exp==obs,'numeral stream disagrees with source')
    for i,t in zip(remaining,src,strict=True):tags[i]=t
    require(''.join(t[0] for t in tags)==flat,'non-bijective PDF digit audit')
    f=io.StringIO();w=csv.writer(f,lineterminator='\n')
    w.writerow(['page','line','column','pdf_token','source_numerals','source_locations','evidence'])
    for p,no,col,t,i,n in positions:
        x=tags[i:i+n]
        w.writerow([p,no,col,t,' '.join(dict.fromkeys(r[1] for r in x)),
          ' | '.join(dict.fromkeys(f'{r[2]}:{r[3]}' for r in x)), ' | '.join(dict.fromkeys(r[4] for r in x))])
    print(f'PASS {len(positions)}/{len(positions)} PDF numeric tokens, {len(tags)}/{len(tags)} digits, content order, exact coverage')
    return f.getvalue().encode()

if __name__=='__main__':
    from pathlib import Path
    import sys
    raw=extract(ROOT/'manuscript.pdf')
    require(Counter(digits(raw))==Counter(digits(extract(ROOT/'manuscript.pdf','-layout'))),'layout extraction')
    data=build(raw,Path(sys.argv[1]).read_text())
    if sys.argv[2:]==['--write']:
        (ROOT/'audit/numerals.csv').write_bytes(data)
    else:
        require(data==(ROOT/'audit/numerals.csv').read_bytes(),'ledger mismatch')
