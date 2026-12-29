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
PALETTE = dict(navy='14305C', red='8C2D19', slate='465264', grid='D6DCE5',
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
    env.update(TEXMFHOME=str(home), TZ='UTC', SOURCE_DATE_EPOCH='1798416000',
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

def parameters():
    g=Plate(178)
    x=lambda a: 35+175*a
    y=lambda h: 31+3000*h
    g.text(35,166,r'\textbf{(a) Rotation and curvature}',color='navy',anchor='l')
    g.text(18,166,r'$h$',color='slate')
    g.text(122,6,r'Rotation $a$')
    fill(g,x(.4),x(.8),y(.001),y(.01),'light')
    for j in range(5): g.ygrid(x(0),x(1),y(.01*j),f'{.01*j:.2f}' if j else '0')
    for j in range(6): g.tick(x(j/5),31,f'{j/5:g}')
    g.line([(x(0),151),(x(0),31),(x(1),31)])
    g.line([(x(a),y(b)) for a,b in [(.4,.001),(.8,.001),(.8,.01),(.4,.01),(.4,.001)]],'teal',.9)
    g.text(x(.6),y(.0055),'example box',color='navy')
    pts=[];other=[]
    for j in range(201):
        a=j/200
        lo,hi=0.,1/3
        for _ in range(60):
            u=(lo+hi)/2
            if (3+a*a*u*u)*u>1: hi=u
            else: lo=u
        require(abs((3+a*a*u*u)*u-1)<1e-14,'threshold')
        pts.append((x(a),y(u**3)))
        other.append((x(a),y(1/(9*(9+a*a)))))
    g.line(pts,'navy',1.45)
    g.line(other,'red',1.0,'4 2')
    g.text(x(.45),y(.0267),'belt threshold',color='navy')
    g.text(x(.42),y(.0155),r'$Q(3)-a^2=2$','radial polynomial contour',color='red')
    g.text(262,166,r'\textbf{(b) Timelike belt}',color='navy',anchor='l')
    g.text(440,166,r'$(Q-a^2)/r^2$','equatorial norm',color='slate',anchor='r')
    a,h=.6,.005
    b=lambda r: 1-h*(r*r+a*a)-2/r
    c=(1/h)**(1/3)
    X=lambda r: 260+180*(r-1.6)/12.4
    Y=lambda v: 34+155*(v+.3)
    zeros=[]
    for lo,hi in [(1.6,c),(c,14)]:
        for _ in range(60):
            z=(lo+hi)/2
            if b(z)*b(lo)>0:lo=z
            else:hi=z
        zeros.append(z)
    fill(g,X(zeros[0]),X(zeros[1]),Y(0),Y(.5),'pale')
    for t in [-.2,0,.2,.4]:g.ygrid(260,440,Y(t),t)
    for r in range(2,15,2):g.tick(X(r),31,r)
    g.line([(260,156),(260,31),(440,31)])
    g.line([(260,Y(0)),(440,Y(0))],'slate',.8)
    g.line([(X(c),Y(0)),(X(c),Y(b(c)))],'teal',.8,'3 2')
    g.line([(X(r),Y(b(r))) for r in (1.6+12.4*j/320 for j in range(321))],'navy',1.45)
    for z in zeros:
        require(abs(b(z))<1e-14,'belt endpoint')
        g.mark(X(z),Y(0),'red',2.2,True)
    g.mark(X(c),Y(b(c)),'teal',2.3)
    g.text(X(c)-10,Y(.314),r'$r_s$',color='teal')
    g.text(X(8.9),Y(.135),r'$T_0$ timelike','unshifted reference field',color='navy')
    g.text(350,6,'Radius $r$')
    return g

def corners(data):
    g=Plate(191)
    g.text(36,180,r'\textbf{(a) Error in the limiting coefficient}',color='navy',anchor='l')
    g.text(267,180,r'\textbf{(b) Weyl splitting}',color='navy',anchor='l')
    for panel,left in enumerate([36,266]):
        X=lambda k:left+17.8*(k+5)
        Y=(lambda v:31+118*(v+8)/6) if not panel else (lambda v:31+118*(v+24)/19)
        g.text(left+89,6,r'$k=\log_{10}(s/d)$','prescribed approach ratios')
        for k in (-5,-3,-1,0,1,3,5): g.tick(X(k),31,k)
        for t in ((-8,-7,-6,-5,-4,-3,-2) if not panel else (-24,-21,-18,-15,-12,-9,-6)):
            g.ygrid(left,left+178,Y(t),r'10^{%d}'%t)
        g.line([(left,151),(left,31),(left+178,31)])
        for j,color,dash in [(1,'red',''),(2,'teal','4 2'),(3,'navy','1 2')]:
            pts=[]
            for k in range(-5,6):
                d=data[f'Q-corner(j={j},k={k})']
                a=D(d['negV_scaled'])
                error=abs(a-D('.056').exp())
                require(abs(error-D(d['lead_err']))<D('1e-63'),'asymptote')
                f=D(d['abs_f'])
                require(abs(f/D(10)**(-4*j-2*abs(k))-D(d['f_scaled']))<D('1e-64'),'splitting')
                val=f if panel else error
                pts.append((X(k),Y(math.log10(float(val)))))
            g.line(pts,color,1.05,dash)
            for x,y in pts:g.mark(x,y,color,1.85,j==2)
            anchor=left+59*(j-1)
            g.line([(anchor,163),(anchor+15,163)],color,1.05,dash)
            g.mark(anchor+7.5,163,color,1.8,j==2)
            g.text(anchor+20,163,'$j=%d$'%j,'corner radius exponent',color=color,anchor='l')
    return g

def render(check):
    data=DATA/'evidence/observations.json'
    figdata={}
    with tempfile.TemporaryDirectory(dir='/tmp',prefix='chiral-figures-') as tmp:
        work=Path(tmp)
        env=tex_env(work)
        for name,plate in [('parameters',parameters()),('corner',corners(json.loads(data.read_text())))]:
            pdf=plate.pdf(work,env,name)
            require(b'/Subtype /Image' not in pdf,name)
            p=FIGS/(name+'.pdf')
            if check:require(p.read_bytes()==pdf,p)
            else:p.write_bytes(pdf)
            figdata[name]=dict(labels=plate.labels,sha256=digest(pdf),source=digest(data.read_bytes()) if name=='corner' else 'Q')
            print(name,digest(pdf))
    labels=json.dumps(figdata,indent=2,sort_keys=True)+'\n'
    if check:require(labels==(FIGS/'labels.json').read_text(),'label ledger')
    else:(FIGS/'labels.json').write_text(labels)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    render(parser.parse_args().check)
