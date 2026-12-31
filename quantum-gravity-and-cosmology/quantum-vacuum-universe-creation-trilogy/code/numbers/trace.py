"""Trace printed digits back to source positions in four diagnostic typesettings."""
from pathlib import Path
import collections, re, subprocess, sys, tempfile, shutil

def text(pdf,flag=()):
    return subprocess.check_output(['pdftotext',*flag,str(pdf),'-']).decode('utf-8')

def tag(src,dest,k):
    srcpos = []
    for ext in ['tex','bbl']:
        name = 'manuscript.'+ext
        lines = (src/name).read_text().splitlines(keepends=True)
        for i,s in enumerate(lines):
            if ext=='tex' and (i<=lines.index("\\begin{document}\n") or 'includegraphics' in s):continue
            if ext=='bbl' and not i:continue
            def change(m):
                if len(m[0])>1:return m[0]
                idx = len(srcpos)
                assert idx < 9**4
                srcpos.append((ext,i+1,m.start()+1,m[0]))
                return str((int(m[0])+1+(idx//(9**k))%9)%10)
            lines[i] = re.sub(r'\\href\{[^}]+\}|[0-9]',change,s)
        (dest/name).write_text(''.join(lines))
    return srcpos

def digits(s):
    return re.findall('[0-9]',s)

def recover(src,pdf,tmp):
    base = text(pdf,['-layout'])
    copies = []
    for k in range(4):
        dest = tmp/str(k)
        dest.mkdir()
        shutil.copytree(src/'figures',dest/"figures")
        positions = tag(src,dest,k)
        for _ in range(3):
            subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-no-shell-escape','manuscript.tex'],
                           cwd=dest,check=True,stdout=subprocess.DEVNULL)
        variant = text(dest/'manuscript.pdf',['-layout'])
        assert [len(digits(p)) for p in variant.split('\f')]==[len(digits(p)) for p in base.split('\f')]
        copies.append(digits(variant))
    labels,seen = [],[]
    for x,*ys in zip(digits(base),*copies,strict=True):
        if all(y==x for y in ys):
            labels.append(None)
            continue
        assert all(y!=x for y in ys),(len(labels),x,ys)
        idx = sum(((int(y)-int(x))%10-1)*9**k for k,y in enumerate(ys))
        ext,line,col,d = positions[idx]
        assert d==x,(idx,len(labels),ext,line,col,d,x)
        seen.append(idx)
        labels.append(f'{ext}.{line}.{col}')
    print('Reconciled',len(seen),'unique literal source digits')
    assert sorted(seen)==list(range(len(positions)))
    return base,labels

token = re.compile(r'[0-9]+(?:\.[0-9]+)?|\.[0-9]+')
plots = {10:'seeds',14:'sampling',26:'reversal'}
def provenance(src,base,labels):
    out = ['page\tline\tcolumn\ttoken\torigin\n']
    figures = {p:collections.Counter(token.findall(text(src/'figures'/(name+'.pdf'),['-layout']))) for p,name in plots.items()}
    for p,page in enumerate(base.split('\f'),1):
        for j,line in enumerate(page.splitlines(),1):
            for m in token.finditer(line):
                x = m[0]
                ids = [labels.pop(0) for _ in digits(x)]
                before = line[:m.start()]
                if None not in ids:
                    origin = ','.join(ids)
                else:
                    assert not any(ids)
                    if line.strip()==str(p):
                        origin='page'
                    elif re.search(r'\([IVX]+$',before):
                        origin='equation'
                    elif re.search(r'\[(?:[0-9]+, )?$',before):
                        origin='reference'
                    elif re.search(r'(?:Theorem|Proposition|Lemma|Definition|^tion|FIG\.|Figure) $',before):
                        origin='counter'
                    elif not before.strip() and line[m.end():].startswith('. '):
                        origin='heading'
                    else:
                        assert p in plots and figures[p][x]>0,(p,line,x)
                        figures[p][x]-=1
                        origin='figure.'+plots[p]
                out.append(f'{p}\t{j}\t{m.start()+1}\t{x}\t{origin}\n')
    assert all(not +c for c in figures.values()) and not labels
    return ''.join(out)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    if len(sys.argv)!=3:raise SystemExit('Usage: python3 trace.py source-directory manuscript.pdf')
    src,pdf=map(Path,sys.argv[1:])
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        base,labels = recover(src,pdf,Path(tmp))
    assert provenance(src,base,labels)==Path(__file__).with_name('occurrences.tsv').read_text()
    print('PASS literal sources, generated numbers and figure text')
