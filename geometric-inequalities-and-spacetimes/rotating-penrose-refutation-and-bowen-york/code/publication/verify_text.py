"""Verify every occurrence in the extracted numeric text. Run from archive root."""
from pathlib import Path
from collections import Counter
import re,sys,subprocess,hashlib,xml.etree.ElementTree as ET
import pymupdf as mu
from values import validate,root
if not __debug__: raise RuntimeError("Enable assertions")
pdf=Path(sys.argv[1])
folder=Path(sys.argv[2])
tok=re.compile(r'[0-9]+(?:\.[0-9]+)*')
def pop(p,opt):
    return subprocess.check_output(['pdftotext',opt,str(p),'-']).decode('utf-8')
s=pop(pdf,'-layout')
assert not re.search(r'[\x00-\x09\x0b\x0d-\x1f]',s)
validated=validate(s)
tex=(folder/'manuscript.tex').read_text()
bbl=(folder/'manuscript.bbl').read_text()
nums=set(tok.findall(tex.split(r'\begin{document}')[1]))
refs=set(tok.findall(bbl))
bibsize=bbl.count(r'\bibitem')
assert bibsize==37
pages=s.split('\f')
assert not pages.pop().strip()
bb=ET.fromstring(pop(pdf,'-bbox')).findall('.//{*}page')
doc=mu.open(pdf)
assert len(pages)==len(bb)==len(doc)==33
assert doc.metadata['author']=='Jannik Schilling'
figs={'Marginal radius':'cuts','High spin':'deficit','Weighted sixth moment':'twist'}
powers={'1018':'10^18','106':'10^6','103':'10^3','102':'10^2','104':'10^4'}
bound={'262':'26^2','8903':'890^3','8904':'890^4','3092':'309^2','8902':'890^2','2644':'264^4'}
rows=[];report=[]
def expand(c,word,parts):
    assert c[word]>0
    c[word]-=1
    c.update(parts)
def positioned(n,page,words):
    # Every numeric character of every bounding-box word must have a matching
    # independently decoded glyph in that rectangle, used exactly once.
    pool=[]
    for block in page.get_text('rawdict')['blocks']:
        for line in block.get('lines',[]):
            for span in line['spans']:
                for ch in span['chars']:
                    if re.fullmatch('[0-9]',ch['c']):
                        x,y,X,Y=ch['bbox']
                        pool.append((ch['c'],(x+X)/2,(y+Y)/2))
    cnt=len(pool)
    for w in words:
        digits=re.findall('[0-9]',w.text or '')
        if not digits:continue
        x,y,X,Y=(float(w.attrib[f]) for f in ('xMin','yMin','xMax','yMax'))
        cand=[p for p in pool if x-.35<=p[1]<=X+.35 and y-.35<=p[2]<=Y+.35]
        for j,d in enumerate(digits):
            opts=[p for p in cand if p[0]==d]
            assert opts,(n,w.text,d,x,y,X,Y,cand)
            p=min(opts,key=lambda a:abs(a[1]-x-(j+.5)*(X-x)/len(digits))+abs(a[2]-(y+Y)/2))
            pool.remove(p);cand.remove(p)
    assert not pool,(n,pool)
    return cnt
seen=[]
for n,(p,w,page) in enumerate(zip(pages,bb,doc),1):
    assert not page.get_images(full=True)
    nd=positioned(n,page,w)
    assert nd==len(re.findall('[0-9]',p))
    c=Counter(tok.findall(p))
    b=Counter(x for word in w for x in tok.findall(word.text or ''))
    m=Counter(tok.findall(page.get_text()))
    fig={};joined={}
    for title,name in figs.items():
        if title in p:
            seen.append(name)
            raw=pop(folder/'figures'/(name+'.pdf'),'-layout')
            assert (folder/'figures'/(name+'.pdf')).read_bytes()==(root/'figures'/(name+'.pdf')).read_bytes()
            left=p.index(title)
            right=p.index('FIG.',left)
            assert Counter(tok.findall(p[left:right]))==Counter(tok.findall(raw))
            for z in tok.finditer(p,left,right):
                fig[z.start()]=name
                if z[0] in powers:joined[z.start()]=powers[z[0]]
    for z in tok.finditer(p):
        if z[0] in bound and n==21:
            joined[z.start()]=bound[z[0]]
            assert joined[z.start()] in tex
    byword=c.copy()
    for pos,power in joined.items():expand(byword,tok.match(p,pos)[0],power.split('^'))
    assert byword==b,(n,byword-b,b-byword)
    bymu=c.copy()
    scripts={}
    for z in re.finditer(r'([mza]20|v70)\b',p):
        word=z[0][1:]
        scripts[z.start()+1]=z[0][0]+'_0^'+word[0]
        assert scripts[z.start()+1] in tex
        expand(bymu,word,list(word))
    assert bymu==m,(n,bymu-m,m-bymu)
    for j,z in enumerate(tok.finditer(p),1):
        a=z.start();v=z[0]
        ln=p.count('\n',0,a)+1
        col=a-p.rfind('\n',0,a)
        line=p.split('\n')[ln-1]
        if ln==1 and n>1:
            assert v==str(n)
            reason='folio'
        elif a in fig:
            reason='figure '+fig[a]+(' '+joined[a] if a in joined else '')
        elif a in joined:reason='power '+joined[a]
        elif a in scripts:reason='indices '+scripts[a]
        elif n>=32:
            if re.match(r'\s*\['+re.escape(v)+r'\]',line) and col<=4:
                assert 1<=int(v)<=bibsize
                reason='bibliography number'
            else:
                assert v in refs,(n,v,line)
                reason='bibliography text'
        elif v in validated:reason=validated[v]
        elif re.search(r'\[[0-9, –]*$',line[:col-1]) and re.match(r'[0-9, –]*\]',line[col-1:]) and 1<=float(v)<=bibsize and '.' not in v:
            reason='citation or interval'
        elif re.search(r'\([IVXAB]+\.$',line[:col-1]) and '.' not in v:
            assert 0<int(v)<30
            reason='equation number'
        elif v in nums:reason='source numeral'
        else:raise AssertionError((n,ln,v,line))
        rows.append((n,j,ln,col,v,reason))
    report.append((n,sum(c.values()),nd))
assert seen==list(figs.values()) and len(rows)==len(tok.findall(s))
ledger='page\tindex\tline\tcolumn\ttoken\tcheck\n'+''.join('\t'.join(map(str,row))+'\n' for row in rows)
if len(sys.argv)>3:
    Path(sys.argv[3]).write_text(ledger)
else:
    assert ledger==(root/'publication/tokens.tsv').read_text()
print('SHA256',hashlib.sha256(pdf.read_bytes()).hexdigest())
print('page tokens digits')
for a in report:print(*a)
print('Numeric tokens',len(rows),'/',len(tok.findall(s)),'PASS')
print('Position-matched digit glyphs',sum(r[2] for r in report),'PASS')
