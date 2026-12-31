"""Check the released PDF and unpacked typesetting sources against the per-occurrence ledger."""
from pathlib import Path
import csv,collections,re,subprocess,sys,io,hashlib
here=Path(__file__).resolve().parent
pdf=Path(sys.argv[1])
src=Path(sys.argv[2])
def read(*opts):
    return subprocess.check_output(['pdftotext',*opts,str(pdf),'-']).decode('utf-8')
pages=read('-layout').split('\f')
while not pages[-1].strip():pages.pop()
raw=read('-bbox')
bbox=raw.split('<page ')[1:]
assert len(bbox)==len(pages)==30
words=[' '.join(re.findall('<word .*?>(.*?)</word>',p)) for p in bbox]
num=re.compile(r'[0-9]+(?:\.[0-9]+)?')
dec=re.compile(r'[0-9]+\.[0-9]+')
values={r['magnitude']:r for r in csv.DictReader((here/'values.tsv').open(),delimiter='\t')}
tex=(src/'manuscript.tex').read_text().split(r'\begin{document}')[1]
bbl=(src/'manuscript.bbl').read_text()
visible=tex.replace(r'\setlength{\tabcolsep}{3.8pt}','')+re.sub(r'\\href\{[^}]+\}', '',bbl)
for f in sorted((here.parent/'figures').glob('*.tex')):
    visible+='\n'.join(l.split(' at ')[-1].split(' {',1)[-1] for l in f.read_text().splitlines() if '\\node' in l)
C=collections.Counter
srcdecs=C(dec.findall(visible))
seen=C(dec.findall('\n'.join(pages)))
assert srcdecs==seen and set(seen)|{'126973'}==set(values),(srcdecs-seen,seen-srcdecs)
# Numerals stacked by TeX which Poppler joins in fixed-layout mode. The position
# checks below disambiguate these from page numbers and ordinary prose numbers.
pairs={4:['21'],6:['02'],19:['21'],20:['21'],22:['101','101','102','103'],23:['104','104'],26:['109','1018','1023','1024']}
intsrc=set(num.findall(visible))
# Independent guide to integer inputs and generated material by page.
domains=[
 'date, detectors, 704 h, confidence, literature',
 'results and literature',
 'constants and transfer, Li and Bub equations',
 'transfer indices and arm lengths',
 'coherence, peak units and inference',
 'coverage, weights and S5 normalization',
 'frequency ticks, masks, group edges and counts',
 'release, confidence and projection',
 'band edges, gain and digitization',
 'Holometer paths, band, plotted ticks and controls',
 'Holometer convention, first exposure and covariance',
 'joint inference and rounding',
 'GPS epochs, strain, PSD reduction and grid',
 'file counts, trial families, minima and literature',
 'Abel integral and path normalization',
 'Legendre recurrence and finite sums',
 'finite part, pupil and angular coefficients',
 'free action, curvature and references',
 'lapse, Fourier indices and constraints',
 'field normalization and optical kernel',
 'VLTI selection, propagation and band inputs',
 'optical table, logarithmic ticks and units',
 'instrument widths, QUEST scales and design time',
 'thesis pages, conclusions and moment indices',
 'orders, remainders and interval tests',
 'finite normalization, angular cutoffs and Bessel expansion',
 'Bessel bounds, precisions, key counts and tests',
 'formal file, instrument designation and disclosure',
 'references and release identifiers',
 'references and release identifiers']
assert bbl.count(r'\bibitem{')==35
for n in range(1,36):
    assert re.search(r'^\s*\['+str(n)+r'\]', '\n'.join(pages[-2:]),re.M),n
out=io.StringIO()
writer=csv.writer(out,delimiter='\t',lineterminator='\n')
writer.writerow(['page','line','column','digits','context','check'])
total=0
for i,(p,w) in enumerate(zip(pages,words),1):
    if i>1:assert p.split()[0]==str(i)
    a=C(num.findall(p)); b=C(num.findall(w))
    for k in pairs.get(i,[]):
        a[k]-=1
        a.update(['10',k[2:]] if k.startswith('10') else list(k))
    assert a==b,(i,a-b,b-a)
    assert set(b)<=intsrc|{str(j) for j in range(1,36)},(i,set(b)-intsrc)
    for ln,line in enumerate(p.splitlines(),1):
        for m in num.finditer(line):
            k=m[0]
            text=' '.join(line[max(0,m.start()-22):m.end()+22].split())
            if k in values:
                r=values[k]
                if r['comparison']!='input, convention or reference':
                    negative=(m.start()>0 and line[m.start()-1] in '−-')
                    assert negative==r['reference'].startswith('-'),(i,line,k)
                detail=r['comparison']+' / '+r['evidence']
            elif k==str(i) and line.strip()==k and ln==1:
                detail='page sequence'
            elif k in pairs.get(i,[]) and not (i==20 and '(21)' in line):
                detail={'21':'stacked 1/2','02':'Hubble index 0 and exponent 2'}.get(k,'10^'+k[2:])+' / separate bounding boxes'
            elif i>=29 and line.strip().startswith('['+k+']') and m.start()<6:
                detail='bibliography sequence'
            else:
                assert k in intsrc or (1<=int(k)<=35)
                detail='source or generated index / '+domains[i-1]
            writer.writerow([i,ln,m.start()+1,k,text,detail]);total+=1
data=out.getvalue()
assert 'α < 0.03192' in pages[0] and not re.search(r'α\s*<\s*0\.03191(?!\d)',' '.join(pages))
if '--emit' in sys.argv:
    print(data,end='')
else:
    assert data==(here/'tokens.tsv').read_text(), 'Different ledger or extraction version'
    print(total,'layout occurrences checked,',sum(len(num.findall(w)) for w in words),'bounding-box tokens reconciled')
    print(sum(seen.values()),'decimal displays,',len(seen),'unique magnitudes')
    print('SHA256',hashlib.sha256(pdf.read_bytes()).hexdigest())
