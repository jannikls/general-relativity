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
\pdfcompresslevel=5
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

import csv
from decimal import Decimal as D, getcontext
getcontext().prec=85
def read(name):return list(map(json.loads,(DATA/name).read_text().splitlines()))
def table(name):return list(csv.DictReader((DATA/name).open()))
def box(r,key,index):return D(sum(r[key][index]))/D(2*10**34)

def axes(p,j,title,lo,hi,yt,xlo,xhi,xt,xlabel):
    left,right=36+j*231,214+j*231
    bot,top=39,p.height-27
    X=lambda x:left+(right-left)*(x-xlo)/(xhi-xlo)
    Y=lambda y:bot+(top-bot)*(y-lo)/(hi-lo)
    p.text(left,top+15,title,'observable','navy','l')
    for y,v in yt:p.ygrid(left,right,Y(y),v,'slate' if y==0 else None)
    for x,v in xt:p.tick(X(x),bot,v)
    p.line([(left,top),(left,bot),(right,bot)],width=.68)
    p.text((left+right)/2,10,xlabel,'coordinate')
    return lambda x,y:(X(float(x)),Y(float(y)))

def series(p,xy,vals,key,openmark=False,sz=1.65):
    pts=[xy(*v) for v in vals]
    p.line(pts,key,1.02,'3 2' if openmark else '')
    for v in pts:p.mark(*v,key,sz,openmark)
def legend(p,x,y,col,txt,hollow=False):
    p.line([(x,y),(x+18,y)],col,1,'3 2' if hollow else '')
    p.mark(x+9,y,col,1.55,hollow)
    p.text(x+23,y,txt,'series',col,'l')

def curve():
    p=Plate(212)
    rows=read('spins.jsonl')
    ticks=[(math.atanh(float(a)),a) for a in ('-0.96','-0.7','0','0.75','0.95','0.99','0.999')]
    for j in range(2):
        vs=['0.09','0.11','0.13','0.15'] if not j else ['-0.16','-0.12','-0.08','-0.04','0']
        xy=axes(p,j,[r'(a)  Spherical magnitude',r'(b)  Principal phase (rad)'][j],
            *[(.084,.16),(-.176,.021)][j],[(float(v),v) for v in vs],ticks[0][0],ticks[-1][0],ticks,'Signed spin $a$')
        for label,col,o in [('Y_total','red',True),('Y_dir','navy',False)]:
            series(p,xy,[(math.atanh(float(t['spin'])),box(t,label,2+j)) for t in rows],col,o,1.07)
    for x,y in [(141,172),(366,94)]:
        legend(p,x,y,'red',r'Total $T_Y$',True)
        legend(p,x,y-14,'navy',r'Direct $D_Y$')
    return p

def basis():
    p=Plate(208)
    data=table('independent/digitized.csv')
    grid={D(v['spin']):v for v in read('spins.jsonl')}
    curves=[[],[],[],[]]
    for r in data:
        a=D(r['chi'])
        b,g,f=[D(r[k]) for k in ('blue_abs','green_abs','TableII')]
        y,s=[box(grid[a],k+'_dir',2) for k in 'YS']
        seriesvals=[max(abs(b-y),abs(g-s)).log10(),max(abs(b-s),abs(g-y)).log10(),100*(f/y-1),100*(s/y-1)]
        for t,v in zip(curves,seriesvals):t.append((a,v))
    for j in range(2):
        yt=[(v,'10^{%d}'%v) for v in (-10,-8,-6,-4)] if not j else [(float(v),v) for v in ('0','0.25','0.50','0.75','1.00')]
        xy=axes(p,j,[r'(a)  Maximum marker residual',r'(b)  Excess over $|D_Y|$ (\%)'][j],
            *[(-10.8,-2.5),(-.115,1.07)][j],yt,0,.95,[(x,str(x)) for x in (0,.2,.4,.6,.8,.95)],'Spin $a$')
        for h,col in enumerate(('red','navy')):
            series(p,xy,curves[2*j+h],col,h==1,1.6)
            legend(p,[89,279][j],[109,166][j]-15*h,col,[['Printed labels','Exchanged labels'],['Table II','Basis change']][j][h],h==1)
    return p

def extreme():
    p=Plate(205)
    val=lambda v,key:tuple(map(D,v[key]))
    comp=lambda a,b:max(sum((x-y)**2 for x,y in zip(val(a,key),val(b,key))).sqrt() for key in ('Y_dir','Y_total','S_dir','S_total'))
    def chart(k,n):
        return json.loads(next((DATA/'records/charts').glob(f'{k}-{n}-*.jsonl')).read_text())
    left=axes(p,0,r'(a)  Change from $64$ to $96$',-20.7,-6.5,
        [(v,'10^{%d}'%v) for v in (-20,-16,-12,-8)],4,12,[(k,k) for k in range(4,13)],r'Gap exponent $k$')
    series(p,left,[(k,comp(chart(k,64),chart(k,96)).log10()) for k in range(4,13)],'slate',False,2)
    right=axes(p,1,r'(b)  Difference from local series',-29,-6.5,
        [(v,'10^{%d}'%v) for v in (-28,-23,-18,-13,-8)],64,112,[(k,k) for k in (64,96,112)],r'Coefficients per element $n$')
    for k,col,op in [(6,'navy',True),(12,'red',False)]:
        row=next(v for v in read('independent/independent.jsonl') if D(v['spin'])==1-D(10)**(-k) and v['level']==2)
        series(p,right,[(n,comp(chart(k,n),row).log10()) for n in ([64,96] if k==6 else [64,96,112])],col,op,2)
        legend(p,367,165-(k==6)*15,col,'$k=%d$'%k,op)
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
        for name,plot in [('curve',curve()),('basis',basis()),('extreme',extreme())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
