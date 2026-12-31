"""Trace all decimal tokens of this edition with disposable pdfLaTeX passes."""
import collections, hashlib, json, os, re, shutil, subprocess, sys, tempfile, zlib
from pathlib import Path
if not __debug__:
    raise SystemExit("Enable assertions")
root = Path(__file__).resolve().parents[1]
pdf = root/'manuscript.pdf'
tex = (root/'manuscript.tex').read_text()
bbl = (root/'manuscript.bbl').read_text()
env = dict(os.environ, TZ='UTC', SOURCE_DATE_EPOCH='1798675200', FORCE_SOURCE_DATE='1')
def run(folder, *cmd):
    p = subprocess.run(cmd, cwd=folder, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        raise RuntimeError(p.stdout[-1300:])
    return p.stdout.decode(errors='replace')
def raw(p):
    return run(p.parent, 'pdftotext','-raw',p.name,'-')
def digits(s):
    return ''.join(re.findall('[0-9]',s))
def vector(p):
    data = p.read_bytes()
    # Read the object streams as well as the literal PDF dictionaries.
    all_data = [data]
    for m in re.finditer(rb'\d+ \d+ obj\s*<<(.*?)>>\s*stream\r?\n',data,re.S):
        head=m[1].split(b'endobj')[-1]
        if re.search(rb'/Type\s*/ObjStm\b',head):
            block=data[m.end():data.index(b'endstream',m.end())]
            all_data.append(zlib.decompress(block) if b'FlateDecode' in head else block)
    blocks=b'\n'.join(all_data)
    assert not re.search(rb'/Subtype\s*/(Image|Type3)\b',blocks),p
    assert b'/FontFile' in blocks
    return len(re.findall(rb'/Type\s*/Page\b',blocks))
def expected_counters(aux):
    names=dict(re.findall(r'^\\newlabel\{([^}]+)\}\{\{([^}]*)\}',aux,re.M))
    refs=dict(re.findall(r'^\\bibcite\{([^}]+)\}\{\{(\d+)\}',aux,re.M))
    assert list(refs)==re.findall(r'\\bibitem\{([^}]+)\}',bbl)
    assert list(refs.values())==[str(i+1) for i in range(len(refs))]
    result=list(refs.values())
    for cite in re.findall(r'\\cite\{([^}]+)\}',tex):
        group=sorted(int(refs[key]) for key in cite.split(','))
        # REVTeX compresses consecutive runs with at least three members.
        for i,k in enumerate(group):
            if 0<i<len(group)-1 and group[i-1]+1==k==group[i+1]-1:
                continue
            result.append(str(k))
    for label in re.findall(r'\\(?:eq)?ref\{([^}]+)\}',tex):
        result.extend(re.findall('[0-9]+',names[label]))
    # Independently count numbered displays, including unlabelled rows.
    for section in tex.split(r'\section{')[1:]:
        n=section.count(r'\begin{equation}')
        for body in re.findall(r'\\begin\{align\}(.*?)\\end\{align\}',section,re.S):
            n+=1+body.count(r'\\')-body.count(r'\notag')
        result.extend(str(i+1) for i in range(n))
    for pattern in [r'\\begin\{(?:theorem|lemma|definition)\}',r'\\begin\{figure\}']:
        result.extend(str(i+1) for i in range(len(re.findall(pattern,tex))))
    return collections.Counter(result)
def encoded(passno):
    # The first pass shifts every printed digit. Four more encode its position.
    origins=[]
    files={}
    for ext,body in [('tex',tex),('bbl',bbl)]:
        hidden=set(range(body.index(r'\begin{document}'))) if ext=='tex' else set()
        for m in re.finditer(r'\\(?:bibitem|href|label|ref|eqref|cite)\{[^}]*\}|\\includegraphics\[[^]]*\]|\\begin\{thebibliography\}\{99\}',body):
            hidden.update(range(m.start(),m.end()))
        out=list(body)
        for match in re.finditer('[0-9]',body):
            i=match.start()
            if i in hidden:
                continue
            c=body[i]
            origins.append((ext,body.count('\n',0,i)+1,i-body.rfind('\n',0,i),c))
            out[i]=str((int(c)+1)%10) if passno==0 else f'{len(origins):04d}'[passno-1]
        files['manuscript.'+ext]=''.join(out)
    assert len(origins)<10000
    return files,origins
def trace(work):
    original=raw(pdf)
    plain=digits(original)
    pages=original.rstrip('\f').split('\f')
    assert vector(pdf)==len(pages)
    (work/'figures').mkdir()
    figs=sorted((root/'figures').glob('*.pdf'))
    assert len(figs)==3
    for p in figs:
        assert vector(p)==1
        shutil.copy(p,work/'figures')
    for f in ('manuscript.tex','manuscript.bbl'):
        shutil.copy(root/f,work)
    def latex():
        run(work,'pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','manuscript.tex')
    for _ in range(3):
        latex()
    assert (work/pdf.name).read_bytes()==pdf.read_bytes(), 'Reference typesetting differs'
    stable={f:(work/f).read_bytes() for f in ('manuscript.aux','manuscript.out')}
    coded=[]
    for n in range(5):
        files,origins=encoded(n)
        for name,value in files.items():
            (work/name).write_text(value)
        for name,value in stable.items():
            (work/name).write_bytes(value)
        latex()
        coded.append(digits(raw(work/pdf.name)))
        assert len(coded[-1])==len(plain),(n,len(coded[-1]),len(plain))
    hits=set()
    tags=[None]*len(plain)
    for i,c in enumerate(plain):
        if coded[0][i]==c:
            assert all(stream[i]==c for stream in coded)
            continue
        idx=int(''.join(stream[i] for stream in coded[1:]))
        assert coded[0][i]==str((int(c)+1)%10) and 1<=idx<=len(origins)
        assert origins[idx-1][3]==c and idx not in hits,(idx,c,i)
        hits.add(idx)
        tags[i]='%s:%d:%d'%origins[idx-1][:3]
    assert len(hits)==len(origins),[o for j,o in enumerate(origins,1) if j not in hits][:8]
    fig_digits=0
    for p in figs:
        fragment=raw(p).strip()
        assert fragment and original.count(fragment)==1,p
        start=len(digits(original[:original.index(fragment)]))
        for j,c in enumerate(digits(fragment)):
            assert tags[start+j] is None and plain[start+j]==c
            tags[start+j]=p.stem+':'+str(j+1)
            fig_digits+=1
    expected=expected_counters(stable['manuscript.aux'].decode())
    observed=collections.Counter()
    records=[]
    at=0
    for pg,body in enumerate(pages,1):
        for j,m in enumerate(re.finditer(r'[0-9]+(?:\.[0-9]+)*|\.[0-9]+',body)):
            last=at+len(digits(m[0]))
            places=tags[at:last]
            assert digits(m[0])==plain[at:last]
            if None in places:
                assert not any(places),(pg,m[0],places)
                if pg>1 and j==0:
                    assert m[0]==str(pg)
                    places=['page']
                else:
                    observed.update(re.findall('[0-9]+',m[0]))
                    places=['counter']
            records.append([pg,m.start()+1,m[0],','.join(places)])
            at=last
    assert observed==expected,(observed-expected,expected-observed)
    assert at==len(plain)
    summary=dict(pages=len(pages),tokens=len(records),digits=len(plain),source_digits=len(hits),
                 figure_digits=fig_digits,counters=sum(observed.values()),unmatched=0,
                 vector_figures=len(figs),image_objects=0,pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest())
    ledger='page\tcharacter\ttoken\torigin\n'+''.join('%d\t%d\t%s\t%s\n'%tuple(item) for item in records)
    return summary,ledger
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        summary,ledger=trace(Path(temp))
    out=root/'publication'
    print(summary)
    if sys.argv[1:]==['--write']:
        (out/'numbers.tsv').write_text(ledger)
        (out/'numbers.json').write_text(json.dumps(summary,indent=2)+'\n')
    else:
        assert not sys.argv[1:]
        assert json.loads((out/'numbers.json').read_text())==summary
        assert (out/'numbers.tsv').read_text()==ledger
