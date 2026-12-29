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

def lo(x):
    return float(x[1:].split(',')[0])*10**int(x.split('e')[1])
def hi(x):
    return float(x.split(',')[1].split(']')[0])*10**int(x.split('e')[1])

def branch():
    p=Plate(186)
    p.text(118,175,r'\textbf{Individual roots}',color='navy')
    p.text(355,175,r'\textbf{Enclosed branch}',color='navy')
    x=lambda a:34+(a-.295)*1260
    y=lambda b:30+(b-.47)*1010
    for v in [48,50,52,54,56,58]:
        p.ygrid(x(.295),x(.44),y(v/100),f'.{v}','slate' if v==50 else None)
    for a in [.30,.32,.34,.36,.38,.40,.42,.44]:
        p.tick(x(a),30,('%.2f'%a)[1:])
    p.line([(x(.295),y(.60)),(x(.295),30),(x(.44),30)],width=.8)
    p.text(6,123,r'$\beta$')
    p.text(126,7,r'Spin $a$')
    modes=[s.split() for s in (DATA/'r2/results/modes.txt').read_text().splitlines()]
    aps=lo(modes[7][3])
    for i,rec in enumerate(modes[:9]):
        p.mark(x(lo(rec[3])),y(lo(rec[8])),'red' if i==0 else 'navy',1.8)
    p.line([(x(.31725),y(.5)+4),(x(.328),y(.535)),(x(.341),y(.535))],'red',.75)
    p.text(x(.344),y(.535),r'$a_2$','r2/results/modes.txt','red','l')
    p.line([(x(.4345),y(.482)+5),(x(.417),y(.548)),(x(.407),y(.548))],'navy',.65)
    p.text(x(.404),y(.548),'detail at right',anchor='r',color='navy')
    x=lambda a:273+(a-.434)*170000
    y=lambda b:30+(b+16)*2.5
    for v in [-10,0,10,20,30]:
        p.ygrid(273,443,y(v),str(v))
    for j in range(5):
        a=.434+j*.00025
        p.tick(x(a),30,('%.5f'%a).rstrip('0')[1:])
    p.text(237,94,r'$10^6(\beta-.4822)$','translated index',rotated=True)
    p.text(358,7,r'Spin $a$')
    for s in (DATA/'r3/coupled/results/branch.txt').read_text().splitlines():
        j,c,bs,*_=s.split()
        l,r=273+int(j)*6.8,273+(int(j)+1)*6.8
        u,v=[y(1e6*(t(bs)-.4822)) for t in (lo,hi)]
        shape=[(l,u),(r,u),(r,v),(l,v),(l,u)]
        fill(p,shape,'bluewash')
        p.line(shape,'slate',.42)
    p.line([(273,160),(273,30),(443,30)],width=.8)
    p.line([(x(aps),30),(x(aps),158)],'red',.9,'3 2')
    p.text(x(aps)+5,153,r'$a_{\rm ps}$',color='red',anchor='l')
    coef=(DATA/'r3/coupled/cert/branch.cpp').read_text().split("const V coefficients[]={")[1].split("};")[0]
    c=[float(re.findall(r'A\("([^"]+)"\)',line)[1]) for line in coef.strip().splitlines()]
    def pred(s):
        a=.434+s/1000
        b=63/64
        kap=(1-b)*(3-b)*(4+2*b)/(2*(b*b+a*a)*(b*b+4*b+13+a*a))
        return x(a),y(1e6*(-sum(z*s**i for i,z in enumerate(c))/kap-.4822))
    p.line([pred(i/200) for i in range(201)],'navy',1.4)
    return p

def contours():
    import cmath
    p=Plate(168)
    p.text(112,157,r'\textbf{Two paths in the $y$ plane}',color='navy')
    p.text(354,157,r'\textbf{The phase loop in the $r$ plane}',color='navy')
    def axis(z):return 113+245*(z.real+2/3),83+245*z.imag
    p.line([(8,83),(218,83)],width=.65)
    b=63/64
    d=-4-b
    def f(z):return (z+1)*(z+1/b)*(z+1/3)*(z+1/d)
    a,c=-1,-1/3
    for i in range(90):
        l,r=(2*a+c)/3,(a+2*c)/3
        if f(l)<f(r):a=l
        else:c=r
    peak=(a+c)/2
    for h,col in [(-1,'navy'),(-1/3,'red')]:
        def spiral(v):
            e=.22*(1+.22**2)
            return axis(h+(peak-h)*v*cmath.exp(1j*((.22+e)*math.log(v)+e*(1-v))))
        p.line([spiral((i/700)**2) for i in range(1,701)],col,1.15)
        p.mark(*axis(h),col,1.85)
        s=1 if h==-1 else -1
        p.text(axis(h)[0],83-13*s,'$-1$' if s==1 else '$-1/3$','exterior horizons',col)
    p.mark(*axis(peak),'slate',1.7)
    p.line([axis(peak),(axis(peak)[0]+13,112)],width=.6)
    p.text(axis(peak)[0]+14,120,r'$y_0$','stationary join')
    p.mark(*axis(-1/b),'slate',1.27,True)
    p.line([axis(-1/b),(16,105)],width=.6)
    p.text(16,113,r'$-1/b$','inner horizon')
    p.text(112,20,r'Static shift, $\rho=0$','spiral parameters')
    o=(.9922+4.5)/2
    rad=o-.9922
    def circ(v):return (353-56*math.cos(v),84-56*math.sin(v))
    p.line([circ(2*math.pi*i/280) for i in range(281)],'navy',1.1)
    p.line([(346,24),(353,28),(346,32)],'navy',1.1)
    p.line([(249,84),(450,84)],width=.65)
    p.mark(353+56*(3-o)/rad,84,'navy',1.85)
    p.text(353+56*(3-o)/rad,96,'$3$','cosmological radius')
    p.mark(297.25,84,'red',1.95)
    p.text(390,20,r'$e=.9922$','left edge')
    p.text(416,74,r'$4.5$','right edge')
    p.line([(296,88),(274,127)],width=.55)
    p.line([(296,80),(274,41)],width=.55)
    p.line([(262,41),(262,127)],'navy',1)
    for dy,col,tex in [(39,'slate','$b$'),(4,'navy','$1$'),(-33,'red','$R_c$')]:
        p.mark(262,84+dy,col,1.6,col=='slate')
        p.text(255,84+dy,tex,'magnified horizon neighborhood',col,'r')
    p.text(262,23,'detail')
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
        for name,plot in [('branch',branch()),('contours',contours())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
