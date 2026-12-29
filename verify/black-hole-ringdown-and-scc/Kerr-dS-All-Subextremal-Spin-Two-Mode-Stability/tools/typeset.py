"""Reproducible pdfLaTeX builds with a private runtime font tree."""
if not __debug__: raise SystemExit("Unoptimized Python required")
import hashlib,os,re,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
TITLE="manuscript"
FIGS=["figures/"+stem+".pdf" for stem in ("parameters","current")]
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def env(work):
    home=work/'texmf'
    home.mkdir()
    for item,digest in [('palatino','a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1'),
                        ('mathpazo','b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15')]:
        p=ROOT/'tools/texlive'/(item+'.tar.xz')
        require(sha(p.read_bytes())==digest,item)
        with tarfile.open(p) as t:t.extractall(home,filter='data')
    e={k:v for k,v in os.environ.items() if not k.startswith(('TEX','BIB','TFM','VFFONTS','T1FONTS','PDFTEX','TEXMF'))}
    e.update(TEXMFHOME=str(home),TZ='UTC',SOURCE_DATE_EPOCH='1798502400',FORCE_SOURCE_DATE='1',
             OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    return e
def compile_pdf(d,job,e,passes=1):
    for _ in range(passes):
        r=subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','-file-line-error',job+'.tex'],
                         cwd=d,env=e,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        require(not r.returncode,r.stdout.decode(errors='replace')[-2400:])
    log=(d/(job+'.log')).read_text(errors='replace')
    bad=[line for line in log.splitlines() if re.search(r'warning[: ]|\berror[:!]|overfull|underfull|missing character|^!|undefined references|multiply defined|font .*not found',line,re.I)]
    require(not bad,bad)
    return (d/(job+'.pdf')).read_bytes()
