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

def sector():
    p=Plate(186)
    p.text(113,175,r'\textbf{Admissible parameters}',color='navy')
    p.text(355,175,r'\textbf{Lowest angular branch}',color='navy')
    xy=lambda q,a:(23+162*q,28+132*a)
    ext=[xy((math.sqrt((1+(i/160)**2)**2+12*(i/160)**2)-1-(i/160)**2)/6,i/160) for i in range(161)]
    fill(p,[xy(0,0),xy(1,1),xy(1.2,1),xy(1.2,0)],'bluewash')
    fill(p,ext+[xy(1,1)],'rose')
    p.line(ext,'slate',.9,'2.5 2')
    p.line([xy(1/3,1),xy(1.2,1),xy(1.2,0)],'slate',.65,'2.5 2')
    p.line([xy(0,1),xy(0,0),xy(1.2,0)],'slate',.8)
    p.line([xy(0,0),xy(1,1)],'navy',1.25)
    for i,lab in [(0,'0'),(1/3,'1/3'),(.6666667,'2/3'),(1,'1')]:
        p.tick(*xy(i,0),lab)
    
    for a in [.5,1]:
        X,Y=xy(0,a)
        p.line([(X-3,Y),(X,Y)])
        p.text(X-6,Y,'$'+str(a)+'$','spin tick',anchor='r')
    p.text(12,132,'$a$')
    p.text(*xy(.126,.91),r'\emph{excluded}')
    p.text(*xy(.46,.79),r'$a>q$',color='red')
    p.text(*xy(.912,.34),r'$a\le q$',color='navy')
    p.text(*xy(.64,.51),r'$a=q$',color='navy')
    p.line([xy(.595,.551),xy(.58,.58)],'navy',.65)
    p.line([xy(.36,.36),xy(.36,.9)],'red',.85)
    for a in [.36,.9]:p.mark(*xy(.36,a),'red',1.95)
    p.text(120,6,r'$q=(r_+/L)^2$','definition of q')
    coord=lambda x,v:(271+173*x,28+132*(v+.25)/1.05)
    for j in [-.2,0,.2,.4,.6,.8]:
        p.ygrid(271,444,coord(0,j)[1],str(j),'slate' if not j else None)
    p.line([coord(0,.8),coord(0,-.25),coord(1,-.25)],'slate',.8)
    for i in range(6):p.tick(*coord(i/5,-.25),('%.1f'%(i/5)).removesuffix('.0'))
    p.text(358,6,r'$x=R/r$')
    p.text(236,93,r'$p^2-\tau^2D$','synchronous form',rotated=True)
    for a,color,deltaY,dash in [(.2,'slate',10,'4 1.8'),(.36,'navy',13,''),(.6,'red',-10,'')]:
        def potential(x):
            q=.36
            p0=q*(1-a*a)/(q+a*a)
            tau=p0*a/q
            D=q*(1-x)*(1+x)**2/(q+q*x+(q+1+a*a)*x*x-a*a*x**3/q)
            return p0*p0-tau*tau*D
        p.line([coord(i/320,potential(i/320)) for i in range(321)],color,1.15,dash)
        x=.43 if a==.36 else .32 if a!=.6 else .49
        xx,yy=coord(x,potential(x))
        p.text(xx,yy+deltaY,'$a=%.2f$'%a,'fixed parameter, R=3/5',color)
    return p

def events():
    p=Plate(203)
    X=lambda a:51+(a-.36)*716
    rows={8:151,10:116,12:81,16:46}
    def arrow(x,y,sign,hollow=False):
        col='navy' if sign==1 else 'red'
        top=y+sign*11
        p.line([(x,y),(x,top)],col,1.15)
        p.line([(x-2.7,top-sign*3.4),(x,top),(x+2.7,top-sign*3.4)],col,1.15)
        p.mark(x,y,col,1.87,hollow)
    for x,sg,label in [(55,1,'Entry'),(120,-1,'Exit')]:
        arrow(x,187-sg*5,sg)
        p.text(x+9,188,label,color='navy' if sg==1 else 'red',anchor='l')
    p.mark(191,188,'slate',1.87,True)
    p.text(200,188,'$j=1$','angular index',anchor='l')
    p.line([(257,181),(257,194)],'slate',.7)
    p.text(267,188,'Growing multiplicity at a checkpoint',anchor='l')
    p.line([(2,171),(456,171)],'grid',.6)
    for i in [36,40,45,50,55,60,65,70,75,80,85,90]:
        x=X(i/100)
        p.line([(x,25),(x,166)],'grid',.5,'1 2')
        p.tick(x,25,'%.2f'%(i/100))
    p.text(245,6,r'Spin $a$ at $R=3/5$','radius')
    for m,y in rows.items():
        p.text(36,y,f'$m={m}$','interval/roots.txt',color='navy',anchor='r')
        p.line([(X(.36),y),(X(.90),y)],'slate',.66)
    for line in (DATA/'count/phase.log').read_text().splitlines():
        if not line.startswith('PASS m '):continue
        n=line.split()
        i=n.index('growing')
        y=rows[int(n[2])]
        for a,count in zip(n[4:i],n[i+2:],strict=True):
            x=X(int(a)/100)
            p.line([(x,y-4),(x,y+4)],'slate',.75)
            p.text(x,y+10,'$'+count+'$','count/phase.log')
    for line in (DATA/'interval/roots.txt').read_text().splitlines():
        m,j,s,a,_=line.split()
        arrow(X(float(a)),rows[int(m)],int(s),bool(int(j)))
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
        for name,plot in [('sector',sector()),('events',events())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
