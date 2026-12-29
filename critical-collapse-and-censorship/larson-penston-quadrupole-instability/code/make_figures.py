"""Produce three vector figures with Palatino labels using pdfLaTeX."""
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
\pdfcompresslevel=3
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

import csv
from decimal import Decimal as D, getcontext
getcontext().prec=90
rows=[list(map(D,r)) for r in list(csv.reader((DATA/'curve.tsv').read_text().splitlines(),delimiter='\t'))[1:]]
mid=list(csv.DictReader((DATA/'midpoints.tsv').read_text().splitlines(),delimiter='\t'))
trial=D('0.010485125355808154923292571600749963167234116615537801365')
printed=D('0.010485125355808154923292571600749963167234')
PALETTE.update(teal='176E70',aqua='C8E1E1',rust='A94429')
def rect(p,l,b,r,t,color):
    fill(p,[(l,b),(r,b),(r,t),(l,t)],color)
def frame(p,l,r,b,t):
    p.line([(l,t),(l,b),(r,b)],'slate',.6)
def growth():
    p=Plate(195)
    p.text(118,184,r'\textbf{Growth exponent}',color='navy')
    p.text(353,184,r'\textbf{Pressure derivative}',color='navy')
    x=lambda q:30+185*q/.0106
    y=lambda s:34+(s-.29)*132/.13
    for v in ['0.30','0.33','0.36','0.39','0.42']:p.ygrid(30,215,y(float(v)),v)
    xf=x(float(trial))
    p.line([(xf,34),(xf,166)],'rust',.75,'3 2')
    p.text(xf-5,161,r'$\kappa_{\rm NS}$',color='rust',anchor='r')
    pts=[(x(float(v/10**9)),y(float((S+(v-m)*H)/10**9))) for l,r,m,S,H,*_ in rows for v in [l,r]]
    p.line(pts,'navy',1.55)
    p.line([(x(q),y((1-9*q)/(3*(1+q)))) for q in (i*.0106/100 for i in range(101))],'teal',1.35,'5 1.5')
    p.text(101,138,r'polar $s(\kappa)$',color='navy')
    p.text(132,83,r'axial $s_{\rm ax}$',color='teal')
    frame(p,30,215,34,166)
    for v in range(0,11,2):p.tick(x(v*.001),34,v)
    p.text(123,8,r'$10^3\kappa$','pressure units')
    x=lambda i:259+(i-.5)*190/98
    y=lambda s:34+(s-3)*132/5.6
    for v in range(4,9):p.ygrid(259,449,y(v),v)
    for i,row in enumerate(rows,1):
        a,b=map(float,row[-2:])
        rect(p,x(i-.5),y(a),x(i+.5)+.01,y(b),'aqua')
        for s in a,b:p.line([(x(i-.5),y(s)),(x(i+.5),y(s))],'teal',.53)
    sec=[(D(b['s_numerical'])-D(a['s_numerical']))/(D(b['q'])-D(a['q'])) for a,b in zip(mid,mid[1:])]
    p.line([(x(i+1.5),y(float(s))) for i,s in enumerate(sec)],'navy',1.15)
    p.line([(259,y(23191/6675)),(449,y(23191/6675))],'rust',.86,'3 2')
    p.text(441,52,r'$s^\prime>3.4743$','exact rational slope bound',color='rust',anchor='r')
    p.text(373,135,'numerical secants',color='navy')
    p.line([(366,128),(350,96)],'navy',.5)
    frame(p,259,449,34,166)
    for i in [1,20,40,60,80,98]:p.tick(x(i),34,i)
    p.text(355,8,'Pressure panel')
    return p
def precision():
    p=Plate(184)
    p.text(110,174,r'\textbf{Visibility threshold}',color='navy')
    p.text(353,174,r'\textbf{Pointwise width ratio}',color='navy')
    x=lambda a:110+18*a
    shift=float((trial-printed)*D('1e43'))
    rect(p,20,81,200,105,'bluewash')
    for i in (-5,5):p.line([(x(i),79),(x(i),111)],'slate',.8)
    for i in range(-5,6):
        p.line([(x(i),79),(x(i),75)],'slate',.55)
        if i in [-5,-3,0,3,5]:p.text(x(i),66,'$%d$'%i,'offset scale')
    p.text(110,146,'Rounding cell',color='slate')
    p.line([(20,132),(20,137),(200,137),(200,132)],'slate',.65)
    a=x(shift-2.5);b=x(shift+.25)
    p.line([(110,79),(110,111)],'slate',.6,'2 2')
    p.line([(a,93),(b,93)],'navy',3.3)
    for s in [a,b]:p.line([(s,87),(s,99)],'navy',1.1)
    p.mark(x(shift),93,'rust',2.2)
    p.line([(x(shift),98),(149,118),(156,118)],'rust',.7)
    p.text(161,119,r'$q_*$',color='rust',anchor='l')
    p.text(110,42,r'$10^{43}(\kappa-d_{41})$','rounding scale')
    p.text(110,16,r'Certified radius $<3\times10^{-43}$','signed rational bounds',color='navy')
    x=lambda i:262+(i-1)*184/97
    y=lambda v:34+118*math.log(v/4000)/math.log(14)
    for v,s in [(5000,'5{,}000'),(10000,'10{,}000'),(20000,'20{,}000'),(50000,'50{,}000')]:
        p.ygrid(259,449,y(v),s,'rust' if v==10000 else None)
    for i,row in enumerate(rows,1):
        ratio=float(D(39500000)/row[6])
        color='teal' if ratio>10000 else 'navy'
        p.line([(x(i),34),(x(i),y(ratio))],'grid',.45)
        p.mark(x(i),y(ratio),color,.91)
    p.text(435,113,r'$42$ of $98$','strict ratio count',color='teal',anchor='r')
    p.text(435,98,'above the line',color='teal',anchor='r')
    frame(p,259,449,34,152)
    for i in [1,20,40,60,80,98]:p.tick(x(i),34,i)
    p.text(354,8,'Pressure panel')
    return p
def sonic():
    p=Plate(177)
    ref=(DATA/'checks/focused.log').read_text().splitlines()[7].split()
    rec=dict(zip(ref[::2],map(D,ref[1::2])))
    require(rec['q']==trial,'fold')
    lam=float(rec['ratio']*(1-rec['s']))
    for j,left in enumerate([32,263]):
        p.text(left+89,166,[r'\textbf{Fractional remainder}',r'\textbf{Difference quotient}'][j],color='navy')
        x=lambda t:left+183*t/6
        y=(lambda a:37+(a+7)*111/7) if not j else (lambda a:37+(a+1)*111/7)
        for v in ([-6,-4,-2,0] if not j else [0,2,4,6]):
            p.ygrid(left,left+183,y(v),r'10^{%d}'%v if v else '1')
        for b,color in [(0,'navy'),(1,'rust')]:
            p.line([(x(0),y(0)),(x(6),y(-6*(lam-b-j)))],color,1.65,'4 1.5' if b else '')
        frame(p,left,left+183,37,148)
        for i in range(7):p.tick(x(i),37,i)
        p.text(left+91,9,r'$-\log_{10}(|x|/x_{\rm ref})$','decades toward sound')
    p.text(146,123,r'density, $\lambda_s-1$','density power',color='rust')
    p.text(99,76,r'state, $\lambda_s$ ',color='navy')
    p.text(326,121,r'density, $\lambda_s-2$','difference quotient power',color='rust')
    p.text(385,69,r'state, $\lambda_s-1$','difference quotient power',color='navy')
    return p
if __name__=='__main__':
    FIGS.mkdir(exist_ok=True)
    env=os.environ.copy()
    env.update(TZ='UTC',SOURCE_DATE_EPOCH='1798502400',FORCE_SOURCE_DATE='1')
    data={}
    with tempfile.TemporaryDirectory() as work:
        for make in [growth,precision,sonic]:
            p=make();name=make.__name__
            data[name]=dict(labels=p.labels)
            (FIGS/(name+'.pdf')).write_bytes(p.pdf(Path(work),env,name))
            print(name,len(p.labels),'labels')
    (FIGS/'labels.json').write_text(json.dumps(data,indent=2)+'\n')
