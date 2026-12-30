"""Reproduce the PDF, then locate every printed digit by source tagging."""
from pathlib import Path
import tempfile,os,sys,subprocess as sp,collections,re,json,hashlib,shutil
if not __debug__:raise SystemExit("Keep assertions enabled")
src=Path(__file__).resolve().parent
env=dict(os.environ,SOURCE_DATE_EPOCH='1798588800',FORCE_SOURCE_DATE='1',TZ='UTC')
tex=(src/'manuscript.tex').read_text()
bbl=(src/'manuscript.bbl').read_text()
def run(path,*cmd):
    p=sp.run(cmd,cwd=path,env=env,stdout=sp.PIPE,stderr=sp.STDOUT)
    if p.returncode:raise RuntimeError(p.stdout.decode(errors='replace')[-1300:])
    return p.stdout
def latex(w):
    run(w,'pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','manuscript.tex')
def build(w):
    for f in ['manuscript.tex','manuscript.bbl','references.bib','preprint.bst']:
        shutil.copy(src/f,w)
    shutil.copytree(src/'figures',w/'figures')
    latex(w)
    run(w,'bibtex','manuscript')
    assert bbl==(w/'manuscript.bbl').read_text()
    for _ in range(3):latex(w)
    for f in ('manuscript.log','manuscript.blg'):
        problems=[l for l in (w/f).read_text(errors='replace').splitlines() if re.search(r'Warning[:\-]|Overfull|Underfull|Missing character|^!|Error:|undefined references',l,re.I)]
        assert not problems,problems
    pdf=w/'manuscript.pdf'
    assert pdf.read_bytes()==(src/pdf.name).read_bytes(),'PDF bytes changed. Check TeX distribution, maps and fonts.'
    for f in [pdf,*sorted((w/'figures').glob('*.pdf'))]:
        assert len(run(w,'pdfimages','-list',str(f)).splitlines())==2
        fonts=run(w,'pdffonts',str(f)).splitlines()[2:]
        assert fonts and all(b'Type 3' not in l and l.split()[-5]==b'yes' for l in fonts)
    print('Isolated rebuild',hashlib.sha256(pdf.read_bytes()).hexdigest(),flush=True)
def raw(p):
    return run(p.parent,'pdftotext','-raw',p.name,'-').decode()
def digits(p):
    return ''.join(re.findall('[0-9]',raw(p)))
def label_data(aux):
    numbers=dict(re.findall(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux,re.M))
    refs=dict(re.findall(r'^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux,re.M))
    expected=[]
    for name in re.findall(r'\\(?:eq)?ref\{([^}]+)\}',tex)+re.findall(r'\\label\{([^}]+)\}',tex):
        expected+=re.findall('[0-9]+',numbers[name])
    for names in re.findall(r'\\cite(?:\[[^\]]+\])?\{([^}]+)\}',tex):
        expected.extend(refs[k] for k in names.split(','))
    expected+=list(refs.values())
    for chapter in tex.split(r'\appendix')[1].split(r'\section{')[1:]:
        expected.extend(str(j+1) for j in range(chapter.count(r'\subsection{')))
    return collections.Counter(expected)
def tagged(w):
    pdf=w/'manuscript.pdf'
    original=raw(pdf)
    plain=digits(pdf)
    stable={f:(w/f).read_bytes() for f in ['manuscript.aux','manuscript.out']}
    origin=[]
    def encode(name,body,passno):
        # Exclude nonprinting arguments, keys, dimensions and PDF bookmark alternatives.
        hidden=set()
        if name=='tex':hidden.update(range(body.index(r'\begin{document}')))
        for m in re.finditer(r'\\(?:bibitem|href|label|ref|eqref)\{[^}]*\}|\\cite(?:\[[^\]]*\])?(\{[^}]*\})|\d+(?:pt|mm)\}|\\begin\{thebibliography\}\{99\}|\{SU\(2\)\}|\{61 or more matrices\}',body):
            hidden.update(range(m.start(1) if m[1] else m.start(),m.end()))
        out=list(body)
        for pos,c in enumerate(body):
            if c in '0123456789' and pos not in hidden:
                origin.append((name,body.count('\n',0,pos)+1,pos-body.rfind('\n',0,pos),c))
                out[pos]=str((int(c)+1)%10) if passno==0 else f'{len(origin):04d}'[passno-1]
        return ''.join(out)
    coded=[]
    for no in range(5):
        origin.clear()
        for suffix,body in [('tex',tex),('bbl',bbl)]:
            (w/('manuscript.'+suffix)).write_text(encode(suffix,body,no))
        for f,b in stable.items():(w/f).write_bytes(b)
        latex(w)
        coded.append(digits(pdf))
        assert len(coded[-1])==len(plain),(no,len(coded[-1]),len(plain))
    assert len(origin)<10000
    hits=set(); tags=[]
    for i,c in enumerate(plain):
        if coded[0][i]==c:
            assert all(code[i]==c for code in coded)
            tags.append(None)
        else:
            assert int(coded[0][i])==(int(c)+1)%10
            idx=int(''.join(col[i] for col in coded[1:]))
            assert idx>=1 and origin[idx-1][3]==c and idx not in hits,(idx,c,origin[idx-1])
            hits.add(idx)
            tags.append(list(origin[idx-1][:3]))
    missing=[v for i,v in enumerate(origin,1) if i not in hits]
    assert not missing,missing[:15]
    print('Individually tagged source digits',len(hits),flush=True)
    for p in (w/'figures').glob('*.pdf'):
        figure=digits(p)
        loc=[m.start() for m in re.finditer(figure,plain)]
        assert len(loc)==1 and not any(tags[loc[0]:loc[0]+len(figure)])
        for k in range(len(figure)):tags[loc[0]+k]=[p.stem,k+1]
    expected=label_data(stable['manuscript.aux'].decode())
    observed=collections.Counter()
    records=[]
    at=0
    for page,body in enumerate(original.rstrip('\f').split('\f'),1):
        nums=list(re.finditer(r'\d+(?:\.\d+)*|\.\d+',body))
        for j,m in enumerate(nums):
            s=m[0]
            last=at+len(s.replace('.',''))
            locations=tags[at:last]
            assert s.replace('.','')==plain[at:last]
            if None in locations:
                assert not any(locations),(s,locations)
                if page>=2 and not j:
                    assert s==str(page)
                    locations=['page']
                else:
                    observed.update(re.findall('[0-9]+',s))
                    locations=['counter']
            records.append([page,s,locations])
            at=last
    assert at==len(plain)
    assert observed==expected,(observed-expected,expected-observed)
    summary=dict(tokens=len(records),digits=len(plain),source_digits=len(hits),pages=page,
                 counter_tokens=sum(observed.values()),unmatched=0,pdf=hashlib.sha256((src/'manuscript.pdf').read_bytes()).hexdigest())
    print(summary)
    return dict(summary=summary,records=records)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        w=Path(d)
        rebuilt=w/'plots'
        run(w,sys.executable,'-B',str(src/'figures.py'),str(rebuilt))
        for f in ['floor.pdf','tests.pdf','slack.pdf']:
            assert (rebuilt/f).read_bytes()==(src/'figures'/f).read_bytes(),f
        for n in ('one','two'):
            desk=w/n
            desk.mkdir()
            build(desk)
        report=tagged(desk)
        if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(report,separators=(',',':'))+'\n')
        else:assert report==json.loads((src/'evidence/numbers.json').read_text())
