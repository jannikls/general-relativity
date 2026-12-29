"""Produce three vector figures with Palatino labels using pdfLaTeX."""
import json, math, os, re, subprocess, tempfile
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
\pdfcompresslevel=LEVEL
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15""".replace('HEIGHT', str(self.height)).replace('LEVEL',str(0 if self.height==179 else 1))]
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

def rect(p,l,r,b,t,c):
    fill(p,[(l,b),(r,b),(r,t),(l,t)],c)

def profiles():
    from scipy.integrate import solve_ivp
    import numpy as np
    p=Plate(212)
    p.text(118,201,r'\textbf{Scalar profiles}',color='navy')
    p.text(357,201,r'\textbf{Central amplitudes}',color='navy')
    x=lambda t:25+54*t
    y=lambda v:46+4.64*v
    for v in [-5,0,10,20,30]:p.ygrid(25,241,y(v),v,'slate' if not v else None)
    for t in range(5):p.tick(x(t),21,t)
    p.text(250,10,'$x$')
    p.text(9,198,'$Q$')
    p.line([(25,21),(25,186)])
    centers=[]
    for i in range(3):
        file=DATA/('cert/geometry/bounds.txt' if i<2 else 'shot/records/r21.tsv')
        a=int(re.search(r'^Q%d \[(\d+),'%i,file.read_text(),re.M)[1])/1e40
        centers.append(a)
    for l,r,b,t in [(88,234,86,167)]:rect(p,l,r,b,t,'bluewash')
    xx=lambda t:88+146*t/4
    yy=lambda v:126+8*v
    p.line([(88,126),(234,126)],'slate',.45)
    p.text(84,yy(-4),'$-4$','inset tick',anchor='r')
    p.text(84,yy(4),'$4$','inset tick',anchor='r')
    for t in range(5):
        p.line([(xx(t),86),(xx(t),89)])
        p.text(xx(t),78,'$%d$'%t,'inset tick')
    for i,(a,col,dash) in enumerate(zip(centers,['slate','navy','red'],['1 2','4 2',''])):
        field=solve_ivp(lambda t,z:[z[1],z[0]-z[0]**3-2*z[1]/t],(1e-10,4),(a,0),method='DOP853',rtol=1e-12,atol=1e-13,dense_output=True)
        ts=np.linspace(0,4,801)
        q=field.sol(ts)[0]
        nodes=np.where(np.diff(np.sign(q)))[0]
        require(len(nodes)==i,'node count')
        p.line([(x(t),y(u)) for t,u in zip(ts,q)],col,1.3,dash)
        p.line([(xx(t),yy(u)) for t,u in zip(ts,q) if abs(u)<=5],col,1.25,dash)
        if i==2:
            from scipy.optimize import brentq
            for j in nodes:
                z=brentq(lambda t:field.sol(t)[0],ts[j],ts[j+1])
                p.mark(xx(z),126,col,1.85,True)
        v=176-30*i
        p.line([(272,v),(293,v)],col,1.4,dash)
        p.text(300,v,'$Q_%d$'%i,'node count',color=col,anchor='l')
        p.text(327,v,('$'+str(math.floor(a*1e5)/1e5)+r'\ldots$'),'lower endpoint truncated from scalar bracket',color=col,anchor='l')
        p.text(450,v,['no nodes','one node','two nodes'][i],anchor='r')
    p.text(360,85,'Radial exclusion',color='navy')
    X=lambda a:273+174*a/45
    rect(p,X(0),X(45),46,62,'bluewash')
    p.line([(X(0),54),(X(45),54)],'navy',1.25)
    for i,a in enumerate(centers):
        p.line([(X(a),49),(X(a),65)],'red' if i==2 else 'slate',.65)
        p.mark(X(a),54,'red' if i==2 else 'navy',2.45)
        p.text(X(a),71,r'$\beta_%d$'%i,'shot index',color='red' if i==2 else 'navy')
    for a in [0,15,30,45]:p.tick(X(a),46,a)
    p.mark(X(45),54,'navy',2.5)
    p.text(360,14,r'$a\sqrt\lambda/\varepsilon$',color='navy')
    return p

def descent():
    from fractions import Fraction as Q
    p=Plate(179)
    p.text(124,168,r'\textbf{Inverse coefficients}',color='navy')
    p.text(355,168,r'\textbf{Infinite residual tail}',color='navy')
    for left,span,step,top,floor in [(31,24,6,1,-17),(268,880,220,2,-86)]:
        X=lambda u:left+182*u/span
        y=lambda u:29+118*(u-floor)/(top-floor)
        for v in ([0,-4,-8,-12,-16] if span==24 else [0,-20,-40,-60,-80]):
            p.ygrid(left,left+182,y(v),'10^{%d}'%v)
        for j in range(0,span+1,step):p.tick(X(j),29,j)
        p.text(X(span/2),5,'$j$' if span==24 else '$P-p$')
        if span==24:
            for n,c,dash,at in [(None,'red','',-0.1),(3,'navy','',-3.1),(1,'slate','4 2',-6.1),(4,'navy','1 2',-11.2)]:
                prev,v=Q(0),Q(1,4-n*n) if n else Q(1,3)
                pts=[]
                for j in range(span+1):
                    w=abs(v) if n else Q(j+1,3)*Q(4,5)**j
                    pts.append((X(j),y(math.log10(float(w)))))
                    if n:prev,v=v,(3*v-Q(3,4)*prev)/(4-n*n)
                p.line(pts,c,1.28,dash)
                for a,b in pts[::3]:p.mark(a,b,c,1.1)
            for i,(n,c,dash) in enumerate([(3,'navy',''),(1,'slate','4 2'),(4,'navy','1 2')]):
                h=72-i*15
                p.line([(39,h),(54,h)],c,1.15,dash)
                p.text(58,h,'$n=%d$'%n,'complementary row',anchor='l',color=c)
            p.text(169,149,'common bound',color='red')
        else:
            h=lambda j:j*math.log10(.8)+math.log10((5*j+25)/3)
            pts=[(X(j),y(h(j))) for j in range(span+1)]
            fill(p,[(left,29),*pts,(X(span),29)],'bluewash')
            p.line(pts,'navy',1.4)
            for j in range(0,span+1,step):p.mark(X(j),y(h(j)),'red',1.9)
            p.text(388,133,r'$\frac{5\ell+25}{3}(4/5)^{\ell}$','sum of inverse bound from d to infinity',color='navy')
            p.text(388,105,r'$\ell=P-p$')
    return p

def limits():
    p=Plate(145)
    p.text(113,134,r'\textbf{Signed detuning}',color='navy')
    p.text(347,134,r'\textbf{Amplitude at positive detuning}',color='navy')
    p.text(113,109,r'$a\sqrt m\le 10^{-9}$','signed estimate',color='navy')
    for l,r,col in [(14,113,'bluewash'),(113,171,'white'),(171,212,'bluewash')]:
        rect(p,l,r,60,84,col)
    p.line([(14,72),(212,72)],'slate')
    for x,label in [(14,'-1'),(113,'0'),(171,'4md_*'),(212,'1')]:
        p.line([(x,58),(x,86)],'slate',.5)
        p.text(x,49,'$'+label+'$','signed window')
    p.text(61,94,'excluded',color='navy')
    p.text(193,94,'excluded',color='navy')
    p.mark(113,72,'navy',2.6)
    p.mark(171,72,'navy',2.6,True)
    p.text(113,23,'$4md$','normalized signed detuning',color='slate')
    p.line([(227,18),(227,120)],'grid')
    X=lambda v:251+44*v
    for y,r,t,c,col in [(94,1,'Amplitude endpoint','red','rose'),(56,2,r'Bounded $\mathcal M$','navy','bluewash')]:
        rect(p,X(0),X(r),y-6,y+6,col)
        p.line([(X(0),y),(X(r),y)],c,1.5)
        p.mark(X(r),y,c,2.1)
        p.text(X(0),y+15,t,anchor='l',color=c)
    p.line([(X(0),36),(X(4.5),36)])
    for j in range(5):p.tick(X(j),36,j)
    p.line([(X(4.33738768),36),(X(4.33738768),109)],'slate',.7,'2 2')
    p.text(X(4.33738768)-4,77,r'$\beta_0$','nodeless center',anchor='r')
    p.text(350,9,r'$a\sqrt\lambda/\varepsilon$')
    return p
if __name__=='__main__':
    FIGS.mkdir(exist_ok=True)
    env=dict(os.environ,SOURCE_DATE_EPOCH='1798502400',FORCE_SOURCE_DATE='1',TZ='UTC')
    book={}
    with tempfile.TemporaryDirectory() as d:
        for chart in (profiles,limits,descent):
            name=chart.__name__
            plate=chart()
            data=plate.pdf(Path(d),env,name)
            require(b'/Subtype /Image' not in data,name)
            (FIGS/(name+'.pdf')).write_bytes(data)
            book[name]=dict(labels=plate.labels)
    (FIGS/'labels.json').write_text(json.dumps(book,indent=2)+'\n')
