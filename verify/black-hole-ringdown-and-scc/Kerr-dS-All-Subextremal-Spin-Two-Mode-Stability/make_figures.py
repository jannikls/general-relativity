#!/usr/bin/env python3
"""Regenerate the two vector plates with pdfLaTeX. Use --check to compare bytes."""
import argparse
from decimal import Decimal as D, getcontext
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parent
DATA = (ROOT / 'code') if (ROOT / 'code').is_dir() else ROOT
FIGS = ROOT / 'figures'
getcontext().prec = 85
PALETTE = dict(navy='14305C', red='8C2D19', slate='4A5568', grid='D6DCE5',
               light='DBE9F1', teal='00756E', pale='EFF6F8', white='FFFFFF')
def require(cond, detail):
    if not cond:
        raise ValueError(detail)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def tex_env(work):
    home = work / 'texmf'
    home.mkdir()
    packs = {
        'mathpazo': 'b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15',
        'palatino': 'a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1',
    }
    if not (ROOT/'tools'/'texlive').is_dir():
        packs = {}  # Use system TeX Live in the public archive.
    for name, sha in packs.items():
        path = ROOT / 'tools' / 'texlive' / (name + '.tar.xz')
        require(digest(path.read_bytes()) == sha, path)
        with tarfile.open(path) as f:
            f.extractall(home, filter='data')
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('TEX', 'BIB', 'TFM', 'VFFONTS', 'T1FONTS', 'PDFTEX'))}
    env.update(TEXMFHOME=str(home), TZ='UTC', SOURCE_DATE_EPOCH='1798502400',
               FORCE_SOURCE_DATE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    return env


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


def fill(g,x0,x1,y0,y1,color):
    g.paths.append(f'{rgb(color)} rg {pt(x0,y0)} {pt(x1-x0,y1-y0)} re f')

def poly(g,pts,color):
    g.paths.append(rgb(color)+' rg '+pt(*pts[0])+' m '+' '.join(pt(*p)+' l' for p in pts[1:])+' h f')
def values(x,c):
    d=1+x+c
    D0=1+x+x*x+c*(1+x)+c*c
    W=(D0+math.sqrt(D0*D0+4*x*c*d))/2
    h=x*c*d/W
    a=math.sqrt(h)
    X=1+h/W
    return (2*W*a/((1+x)*(x+c)*(1+c)),2*a*X/(c*d-x+2*h),2*a*X/(d-x*c+2*h))

def parameters():
    g=Plate(186)
    for left,cap in zip([28,264],[r'\textbf{(a) Horizon ratios}',r'\textbf{(b) Frequency window at $c=2$}']):
        g.text(left,176,cap,'fixed radius ratio',color='navy',anchor='l')
        x=lambda t:left+183*t
        y=lambda t:34+122*t
        if left==28:
            pts=[(x(1),y(0))]
            for i in range(1,151):
                lo,hi=0.,1.
                for _ in range(60):
                    mid=(lo+hi)/2
                    if values(mid,150/i)[0]>1:hi=mid
                    else:lo=mid
                require(abs(values(mid,150/i)[0]-1)<2e-14,'spin contour')
                pts.append((x(mid),y(i/150)))
            poly(g,pts+[(x(1),y(1))],'light')
            g.line(pts,'navy',1.12)
            g.text(x(.69),y(.78),'$a/M>1$','exact spin comparison','navy')
            g.text(x(.18),y(.37),'$a/M<1$','exact spin comparison')
            g.text(x(.5),y(1)+7,'Nariai')
            g.text(x(.5),y(0)+7,'Kerr limit')
            g.text(x(1)+9,y(.52),'Extremal',rotated=True)
            g.text(x(.07),y(.78),'Static',rotated=True)
            g.text(4,y(.5),'$1/c$','reciprocal radius',rotated=True)
            g.mark(x(.9),y(.5),'red',2)
            g.text(x(.86),y(.5),'$(0.9,0.5)$','ultraspinning example','red','r')
            g.line([(x(0),y(1)),(x(1),y(1)),(x(1),y(0)),(x(0),y(0))],'slate',.8,'3 2')
            for j in [0,.5,1]:g.text(x(0)-4,y(j),'$%g$'%j,'ordinate tick',anchor='r')
        else:
            curves=[[(x(t*t/22500),y(values(t*t/22500,2)[k]/.6)) for t in range(151)] for k in (1,2)]
            poly(g,curves[0]+curves[1][::-1],'light')
            for j in range(4):g.ygrid(x(0),x(1),y(j/3),f'{j/5:g}')
            for pts,col in zip(curves,['navy','red']):g.line(pts,col,1.12)
            g.line([(x(0),y(0)),(x(1),y(0))])
            g.text(x(.75),y(.88),r'$\beta_+$',color='red')
            g.text(x(.75),y(.17),r'$\beta_-$',color='navy')
            g.text(235,y(.5),r'$\omega/p$',rotated=True)
        for t in [0,.25,.5,.75,1]:g.tick(x(t),34,f'{t:g}')
        g.line([(x(0),y(0)),(x(0),y(1))],'slate',.9)
        g.text(x(.5),7,'$x$')
    return g

def current():
    g=Plate(166)
    for i,left in enumerate([26,261]):
        x=lambda u:left+184*(u-1)/4
        y=lambda v:60+4.4*v
        g.text(left,154,[r'\textbf{(a) Phase momentum}',r'\textbf{(b) Effective potential}'][i],color='navy',anchor='l')
        for t in (1,2,5):
            g.line([(x(t),34),(x(t),141)],'grid' if t!=2 else 'slate',.65,'2 2')
            g.text(x(t),24,{1:'$1$',2:'$o$',5:'$Z$'}[t],'radial endpoint')
        g.line([(x(1),60),(x(5),60)])
        g.text(left-4,60,'$0$','ordinate origin',anchor='r')
        def val(u,bent):
            l=u-2
            k=1/6 if bent and u>=2 else 0
            if i==0:return 6*l*(1+k*(5-u))
            return 6/u+12.8-3*u+(36*l*l*k*(2+k*(5-u))/(u*(u-1)) if k else 0)
        for bend,color in [(True,'red'),(False,'navy')]:
            g.line([(x(t/40),y(val(t/40,bend))) for t in range(80 if bend else 40,201)],color,1.2,'4 2' if bend else '')
        for bend,color in [(True,'red'),(False,'navy')]:
            g.mark(x(5),y(val(5,bend)),color)
        g.text(x(3.75),y(val(3.75,True))+11,[r'$q_*$',r'$V_*$'][i],color='red')
        g.text(x(3.6),y(val(3.6,False))-11,[r'$q$',r'$V$'][i],color='navy')
        g.text(x(3),7,'$y$')
    return g

def render(check):
    figdata={}
    with tempfile.TemporaryDirectory(prefix='horizons-') as tmp:
        work=Path(tmp)
        env=tex_env(work)
        for name,plate in [('parameters',parameters()),('current',current())]:
            pdf=plate.pdf(work,env,name)
            require(b'/Subtype /Image' not in pdf,name)
            p=FIGS/(name+'.pdf')
            if check:require(p.read_bytes()==pdf,p)
            else:p.write_bytes(pdf)
            figdata[name]=dict(labels=plate.labels,sha256=digest(pdf))
            print(name,digest(pdf))
    labels=json.dumps(figdata,indent=2,sort_keys=True)+'\n'
    if check:require(labels==(FIGS/'labels.json').read_text(),'label ledger')
    else:(FIGS/'labels.json').write_text(labels)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    render(parser.parse_args().check)
