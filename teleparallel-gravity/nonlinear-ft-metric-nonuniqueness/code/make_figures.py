"""Draw the three plates with PDF paths and selectable Palatino labels."""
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
\pdfcompresslevel=1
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


def heading(p,x,y,label):
    p.text(x,y,r'\textbf{'+label+'}',color='navy',anchor='l')
def split(p,y):
    p.line([(229,15),(229,y)],'grid',.52)
def returns():
    p=Plate(186)
    split(p,176)
    heading(p,6,173,'A.  Radius on one level')
    heading(p,239,173,'B.  Matching the finite part')
    s=(DATA/'records/check_exterior.log').read_text()
    row=next(l for l in s.splitlines() if l.startswith('  fold_data 3 '))
    P,_,_,_,pE=[float(x) for x in re.findall(r'\[([^\s]+) ',row)]
    E=pE/P;R=3;phi=1+P/1000;M=phi**-2
    d=P*(1+P/(2000*phi))/12;Y=(1+P/(500*phi))/12
    a=P*R**3/6;b=d**2*R**5;k=4*d*Y*R**6.5
    def integrand(z):
        u=z*z;x=(1-u)**2;dx=2*(u-1)
        h=1+x+x*x;g=h+x**3+x**4;dh=dx*(1+2*x);dg=dh+dx*x**2*(3+4*x)
        D=(2-u)*(a*h-b*g);Dv=(2-u)*(a*dh-b*dg)-(a*h-b*g)
        return k*(1-u)**11*(-24*D-3*(1-u)*Dv)/D**2.5
    def data(z):
        u=z*z;x=(1-u)**2;r=R*x
        h=1+x+x*x;D=(2-u)*(a*h-b*(h+x**3+x**4))
        L=math.sqrt(r*D)
        m=160;step=z/(2*m)
        I=step/3*sum((1 if i in (0,2*m) else 4 if i%2 else 2)*integrand(i*step) for i in range(2*m+1))
        return r,z*L,L*(-k*(1-u)**12/D**1.5+z*(E+I))
    def left(r,j):return (32+(r-2)*171,91+34*j)
    def right(j,c):return (367+61*j,151+11*c)
    for y in [-1,0,1]:p.ygrid(32,212,left(2,y)[1],y,'slate' if not y else None)
    for x in [2,2.5,3]:p.tick(left(x,0)[0],29,x)
    p.line([(32,29),(212,29)])
    p.line([(32,29),(32,153)])
    p.text(120,6,'Areal radius $r$')
    p.text(9,148,'$J$')
    for y in [0,-2,-4,-6,-8]:p.ygrid(275,458,right(0,y)[1],y)
    for x in [-1,0,1]:p.tick(right(x,0)[0],29,x)
    p.line([(275,29),(458,29)])
    p.line([(367,29),(367,151)],'slate',.65,'2 2')
    p.text(367,6,'Signed root $J$')
    p.text(253,104,'$C=JB$',rotated=True)
    zN=math.sqrt(1-(12*M/P/R**3)**(1/6))
    for sign,col in [(-1,'navy'),(1,'red')]:
        pts=[data(sign*i*math.sqrt(1-math.sqrt(2/R))/280) for i in range(281)]
        p.line([left(r,j) for r,j,c in pts],col,1.42)
        r,j,c=data(sign*zN)
        p.mark(*left(r,j),col,2.45,True)
        pts=[data(sign*i*.26/180) for i in range(181)]
        p.line([right(j,c) for r,j,c in pts],col,1.42)
        if sign>0:p.line([right(j,c-2*E*j) for r,j,c in pts],'slate',.95,'3 2')
    p.text(43,123,'Return',color='red',anchor='l')
    p.text(43,61,'Departure',color='navy',anchor='l')
    p.mark(203,91,'slate',2)
    p.text(192,99,'Fold',anchor='r')
    p.mark(*right(0,data(0)[2]),'navy',1.9)
    p.text(405,119,'Reversed')
    p.text(394,59,'Matched',color='red')
    _,j,c=data(.186)
    p.line([(404,64),right(j,c)],'red',.55)
    return p

def residuals():
    p=Plate(185);split(p,176)
    heading(p,5,172,'A.  Raw action at the fold')
    heading(p,238,172,'B.  Cartesian torsion')
    rows=[list(map(float,row.split())) for row in (DATA/'records/precision.log').read_text().splitlines()[1:]]
    def y(v):return 37+.85*(v+130)
    for t in (0,-40,-80,-120):p.ygrid(40,217,y(t),t)
    p.line([(40,30),(217,30)])
    p.line([(40,30),(40,154)])
    p.text(9,93,r'$\log_{10}\max|\mathrm{EL}|$','raw density residual',rotated=True)
    for i,(r,a,b) in enumerate(rows):
        x=55+29*i
        p.tick(x,30,int(r))
        p.line([(x,y(math.log10(a))),(x,y(math.log10(b)))],'grid',.78)
        p.mark(x,y(math.log10(a)),'navy',2.05)
        p.mark(x,y(math.log10(b)),'red',2.05,True)
    p.text(129,6,'Turn radius $R$')
    p.text(129,126,'Opposite quadratic sign',color='red')
    p.text(129,58,'Prescribed action',color='navy')
    p.text(249,94,r'$\log_{10}\max|S|$','Cartesian torsion',rotated=True)
    def axes(r,t):return (278+11.4*math.log10(r),154+3.95*math.log10(t))
    for t in (-5,-10,-15,-20,-25,-30):p.ygrid(278,452,axes(1,10.**t)[1],t)
    for i in (0,3,6,9,12,15):p.tick(axes(10**i,1)[0],30,i)
    p.line([(278,30),(452,30)])
    p.line([(278,30),(278,154)])
    p.text(365,6,r'$\log_{10} r$','radius in mass units')
    log=(DATA/'records/experiment.log').read_text().splitlines()
    for kind,col in [('fast','navy'),('slow','red')]:
        data=[(float(l.split()[1]),float(l.split()[-4])) for l in log if l.startswith('r= ') and kind in l]
        points=[axes(r,w/r**2) for r,w in data]
        p.line(points,col,1.12,'3 2' if kind=='slow' else '')
        for pt0 in points:p.mark(*pt0,col,1.85,kind=='slow')
    p.text(401,111,r'$r^{-3/2}$','free fall slope','red')
    p.text(370,72,r'$r^{-2}$','stationary slope','navy')
    return p

def sectors():
    p=Plate(192);split(p,183)
    heading(p,5,180,'A.  Local vacuum data')
    heading(p,239,180,'B.  Angular coefficients')
    for y,lab,desc,col in [(147,r'$dT=0$','Einstein metric','navy'),(115,r'$J\ne0$','Signed quadrature','red'),(83,r'$J=0$','Static equilibrium','navy'),(51,r'$\sin\psi\ne0$','Rotated data','navy')]:
        fill(p,[(5,y-12),(216,y-12),(216,y+12),(5,y+12)],'rose' if col=='red' else 'bluewash')
        p.line([(5,y-12),(5,y+12)],col,1.8)
        p.text(45,y,lab,'sector criterion',col)
        p.text(88,y,desc,color=col,anchor='l')
    p.text(110,24,r'Last three rows have $dT\ne0$.','classification')
    p.text(110,10,r'Middle pair has $\sin\psi=0$.','classification')
    def axis(x,y):return (268+x*85,92+y*17)
    fill(p,[axis(x,y) for x,y in [(.25,-3.6),(1.75,-3.6),(1.75,3.8),(.25,3.8)]],'bluewash')
    for y in [-3,-2,-1,0,1,2,3]:p.ygrid(268,438,axis(0,y)[1],y,'slate' if y==0 else None)
    for x in [0,.25,1,1.75,2]:p.tick(axis(x,0)[0],30,x)
    p.line([(268,30),(438,30)])
    p.line([(268,30),(268,157)])
    p.line([axis(1,-3.6),axis(1,3.8)],'slate',.65,'2 2')
    for a,col,label in [(.5,'navy',r'$\mathsf{E}/(rM)$'),(3.5,'red',r'$\mathsf{O}/(rM)$')]:
        p.line([axis(0,a),axis(2,a-4)],col,1.3)
        p.mark(*axis(1,a-2),col,1.95)
        p.mark(*axis(a/2,0),col,1.95,True)
        p.text(*axis(.62,a-1.24+1.06),label,color=col)
    p.text(365,7,'$X/M$')
    p.text(389,145,'Null level')
    p.line([(363,142),(353,138)],width=.55)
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
        for name,plot in [('return',returns()),('residuals',residuals()),('sectors',sectors())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
