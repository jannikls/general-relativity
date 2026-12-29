"""Produce two vector figures with Palatino labels using pdfLaTeX."""
import argparse, hashlib, json, math, os, re, subprocess, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "code" if (ROOT / "code").is_dir() else ROOT
FIGS = ROOT / "figures"
PALETTE = dict(navy='14305C', red='8C2D19', slate='465264', grid='D6DCE5',
               light='E8EBF0', white='FFFFFF', bluewash='EDF2F8', rose='FBF0EC')
def require(cond, detail):
    if not cond: raise ValueError(detail)

def rgb(key):
    return ' '.join(f'{v/255:.6f}' for v in bytes.fromhex(PALETTE[key]))


def pt(x, y):
    return f'{x:.4f} {y:.4f}'


class Plate:
    """Direct PDF paths in big points and typeset, selectable Palatino labels."""
    def __init__(self, height):
        self.height = height
        self.paths = ['q 1 J 1 j']
        self.labels = []

    def line(self, points, color='slate', width=0.6, dash=''):
        (x, y), *rest = points
        cmd = f'{rgb(color)} RG {width} w [{dash}] 0 d {pt(x,y)} m'
        cmd += ''.join(' ' + pt(a, b) + ' l' for a, b in rest)
        self.paths.append(cmd + ' S')

    def mark(self, x, y, color, size=1.6, hollow=False):
        a = size
        b = a * 0.55228475
        self.paths.append(
            f"{rgb('white' if hollow else color)} rg {rgb(color)} RG {0.5*a:.4f} w [] 0 d "
            f"{pt(x+a,y)} m {pt(x+a,y+b)} {pt(x+b,y+a)} {pt(x,y+a)} c "
            f"{pt(x-b,y+a)} {pt(x-a,y+b)} {pt(x-a,y)} c "
            f"{pt(x-a,y-b)} {pt(x-b,y-a)} {pt(x,y-a)} c "
            f"{pt(x+b,y-a)} {pt(x+a,y-b)} {pt(x+a,y)} c h "
            + ('B' if hollow else 'f'))

    def text(self, x, y, value, source='descriptive label', color='slate',
             anchor='', rotated=False):
        numbers = re.findall(r'\d+(?:\.\d+)?', value)
        require(not numbers or source != 'descriptive label', value)
        self.labels.append(dict(x=round(x, 4), y=round(y, 4), tex=value,
                                numbers=numbers, source=source,
                                color=color, anchor=anchor, rotated=rotated))

    def ygrid(self, left, right, y, value, emphasis=None):
        self.line([(left, y), (right, y)], emphasis or 'grid',
                  0.72 if emphasis else 0.52, '2 2' if emphasis else '')
        self.text(left-5, y, f'${value}$', 'ordinate tick', anchor='r')

    def tick(self, x, y, value, top=False):
        s = 1 if top else -1
        self.line([(x, y), (x, y + s*2.7)])
        self.text(x, y + 10*s, f'${value}$', 'abscissa tick')

    def tex(self):
        src = [r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,graphicx,xcolor}
\usepackage[paperwidth=460bp,paperheight=HEIGHTbp,margin=0bp]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15""".replace('HEIGHT', str(self.height))]
        src += [r'\definecolor{%s}{HTML}{%s}' % row for row in PALETTE.items()]
        src += [r'\begin{document}\setlength{\unitlength}{1bp}\small',
                r'\noindent\begin{picture}(459,%d)' % (self.height-1),
                r'\put(0,0){\pdfliteral page{', *self.paths, 'Q}}']
        for d in self.labels:
            lab = r'\color{%s}%s' % (d['color'], d['tex'])
            if d['rotated']:
                lab = r'\rotatebox[origin=c]{90}{%s}' % lab
            src.append(r'\put(%.4f,%.4f){\makebox(0,0)[%s]{%s}}' %
                       (d['x'], d['y']-1, d['anchor'], lab))
        return '\n'.join(src + [r'\end{picture}\par\end{document}'])

    def pdf(self, work, env, name):
        (work / (name+'.tex')).write_text(self.tex())
        build = subprocess.run(['pdflatex', '-interaction=nonstopmode',
                                '-halt-on-error', '-no-shell-escape', name+'.tex'],
                               cwd=work, env=env, capture_output=True)
        require(not build.returncode, build.stdout.decode(errors='replace')[-2400:])
        log = (work / (name+'.log')).read_text(errors='replace')
        bad = re.findall(r'^.*(?:warning|overfull|underfull|missing character|^!).*$',
                         log, re.I | re.M)
        require(not bad, bad)
        return (work / (name+'.pdf')).read_bytes()


def fill(p,points,color):
    (x,y),*rest=points
    p.paths.append(f'{rgb(color)} rg {pt(x,y)} m '+''.join(pt(a,b)+' l ' for a,b in rest)+'h f')

import sys
sys.path.insert(0,str(DATA/'elastic'))
from planes import load,fixed_mass,degrees
from circuit import BASES

def edge():
    p=Plate(186)
    b=float(load(32,'b')[1][0])
    s=float(load(32,'s')[1][0])
    a=1-b/s
    X=lambda h:42+169*h/.02
    Y=lambda v:32+(v-.712)*122/.014
    left,right=42,211
    p.text(126,174,r'\textbf{Elastic boundary}',color='navy')
    p.text(353,174,r'\textbf{Gap to the one-mass solution}',color='navy')
    fill(p,[(left,32),(left,Y(b)),(X(a),Y(b)),(right,Y(s*.98)),(right,32)],'bluewash')
    for v in [.712,.716,.720,.724]:
        p.ygrid(left,right,Y(v),f'{v:.3f}')
    for h in [0,.005,.01,.015,.02]:
        p.tick(X(h),32,'0' if not h else f'{h:.3f}')
    p.line([(left,154),(left,32),(right,32)])
    p.line([(X(a),32),(X(a),Y(b))],'slate',.6,'2 2')
    p.line([(left,Y(b)),(X(a),Y(b))],'red',1.45)
    p.line([(X(a),Y(b)),(right,Y(s*.98))],'navy',1.45)
    p.mark(X(a),Y(b),'red',1.8,True)
    p.text(53,Y(b)+10,r'$b_{32}$','unit price',color='red')
    p.text(171,116,r'$s_{32}(1-|h|)$','sector price',color='navy')
    p.text(126,7,'$|h|$')
    p.text(23,155,'$q$')
    p.line([(227,3),(227,181)],'grid',.6)
    left,right=273,452
    X=lambda n:left+9+(n-8)*151/24
    Y=lambda v:32+(v+13)*122/11
    for v in [-12,-10,-8,-6,-4]:
        p.ygrid(left,right,Y(v),r'10^{%d}'%v)
    p.line([(left,154),(left,32),(right,32)])
    p.text(250,156,r'$b_n-q_*$')
    lo,hi=fixed_mass()
    for n in degrees:
        p.tick(X(n),32,n)
        t=load(n,'b')[1][0]
        v=Y(math.log10(float(t-lo)))
        assert abs(v-Y(math.log10(float(t-hi))))<1e-8
        p.line([(X(n),32),(X(n),v)],'grid',1.05)
        p.mark(X(n),v,'navy',2.45)
    p.text(357,7,'Taylor degree $n$')
    return p

def blocks():
    p=Plate(220)
    X=lambda j:34+(j-1)*13.2
    Y=lambda j:31+(j-4)*5.05
    for v in range(4,36,4):
        p.ygrid(27,452,Y(v),v)
    for k in [1]+list(range(4,33,4)):
        p.tick(X(k),31,k)
    p.text(13,193,'$J$')
    p.text(240,6,'Mass block $j$')
    p.line([(27,194),(27,31),(452,31)])
    for k in range(4,33,4):
        p.line([(X(k),31),(X(k),194)],'grid',.5,'1 2')
    p.mark(66,206,'navy',1.47)
    p.text(74,206,r'Variable $B$ weight',anchor='l')
    p.mark(186,206,'red',1.62,True)
    p.text(194,206,r'Fixed $A$ weight',anchor='l')
    p.line([(302,206),(321,206)],'slate',.7,'2 2')
    p.text(328,206,r'$J=j+3$','spin cutoff',anchor='l')
    p.line([(X(3),Y(6)),(X(32),Y(35))],'slate',.7,'2 2')
    p.mark(X(1),Y(4),'navy',1.47)
    for k,basis in enumerate(BASES,2):
        for j in basis:p.mark(X(k),Y(j+4),'navy',1.47)
        p.mark(X(k)+4.2,Y(2*(k//2+1)),'red',1.62,True)
    return p

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--check',action='store_true')
    args=ap.parse_args()
    records={}
    with tempfile.TemporaryDirectory() as work:
        env=dict(os.environ,SOURCE_DATE_EPOCH='1798502400',TZ='UTC',FORCE_SOURCE_DATE='1',
                 OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GRPROOF_LOCAL_MAX_THREADS='2')
        FIGS.mkdir(exist_ok=True)
        for name,plot in [('edge',edge()),('blocks',blocks())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
