"""Produce three vector figures with Palatino labels using pdfLaTeX."""
import argparse, hashlib, json, math, os, re, subprocess, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "code" if (ROOT / "code").is_dir() else ROOT
FIGS = ROOT / "figures"
PALETTE = dict(navy='14305C', red='8C2D19', slate='4A5568', grid='D6DCE5',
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

def records():
    rows={}
    for line in (DATA/'certificate.txt').read_text().splitlines():
        bits=line.split()
        n={'arc':2,'cut':4,'sample':3}[bits[0]]
        key=(bits[0],*map(int,bits[1:n]))
        rows[key]=[(hi(w)+lo(w))/2 for w in bits[n:]]
    return rows
data=records()
def axes(p,left,right,yrange,xrange,yt,xt,title,xname):
    a,b=xrange
    l,h=yrange
    X=lambda v:left+(right-left)*(v-a)/(b-a)
    Y=lambda v:32+126*(v-l)/(h-l)
    p.text((left+right)/2,173,r'\textbf{'+title+'}','axis label','navy')
    for value in yt:
        p.ygrid(left,right,Y(float(value)),str(value),'slate' if float(value)==0 and l<0 else None)
    for value in xt:
        p.tick(X(float(value)),32,str(value))
    p.line([(left,158),(left,32),(right,32)],width=.8)
    p.text((left+right)/2,6,xname,'axis label')
    return X,Y

def finite():
    p=Plate(182)
    X,Y=axes(p,25,218,(-.7,6.45),(0,.15),[0,2,4,6],['0','0.03','0.06','0.09','0.12','0.15'],'Ground radicands',r'Rotation parameter $t$')
    p.line([(X(0),Y(2.25)),(X(.15),Y(2.25))],'slate',.8,'3 2')
    for m,c,start in [(1,'slate',2.25),(2,'red',2.25),(3,'navy',6.25)]:
        pts=[(X(0),Y(start))]+[(X(i/128),Y(data['sample',i,m][0])) for i in range(1,20)]
        p.line(pts,c,1)
        for a,b in pts:p.mark(a,b,c,1.3)
    for m,x,y,c in [(3,.047,4.90,'navy'),(2,.057,.48,'red'),(1,.135,1.15,'slate')]:
        p.text(X(x),Y(y),r'$d_%s$'%m,'azimuth',c)
    p.text(X(.135),Y(2.68),r'$d_0$','azimuth','slate')
    X,Y=axes(p,264,449,(-.31,.86),(.27,.39),['-0.2','0','0.25','0.5','0.75'],['0.28','0.30','0.32','0.34','0.36','0.38'],'Quadrupole near equality',r'Spin $s=a/M$')
    pts=[(X(math.sqrt(i/(128-i))),Y(data['sample',i,2][0])) for i in range(9,17)]
    p.line(pts,'red',1.05)
    for a,b in pts:p.mark(a,b,'red',1.45)
    for h,tx,ty,lab in [(1,.345,.44,r'$\Delta=1$'),(0,.325,-.14,'BF')]:
        a,b=X(data['cut',2,0,h][1]),Y(h/4)
        p.line([(a,32),(a,b)],'navy',.75,'2 2')
        p.line([(a,b),(X(tx),Y(ty)-6 if h else Y(ty)+5)],'navy',.65)
        p.mark(a,b,'navy',2.3,True)
        p.text(X(tx),Y(ty),lab,'threshold','navy')
    return p

def sequence():
    p=Plate(182)
    X,Y=axes(p,30,219,(.30,.51),(1,34),['0.3','0.35','0.4','0.45','0.5'],[2,8,14,20,26,32],'Crossing spin',r'Azimuth $|m|$')
    U,V=axes(p,262,449,(.13,.59),(0,.51),['0.15','0.25','0.35','0.45','0.55'],['0','0.1','0.2','0.3','0.4','0.5'],'Scaled distance to half spin',r'Inverse azimuth $1/|m|$')
    p.line([(X(1),Y(.5)),(X(34),Y(.5))],'slate',.8,'3 2')
    k=5*math.sqrt(3)*(2-math.sqrt(2))/32
    p.line([(U(0),V(k)),(U(.51),V(k))],'slate',.8,'3 2')
    for i,(h,col,label) in enumerate([(9,'slate',r'$\Delta=2$'),(1,'red',r'$\Delta=1$'),(0,'navy','BF')]):
        for m in range(3 if h==9 else 2,34):
            s=data['cut',m,0,h][1]
            p.mark(X(m),Y(s),col,1.34)
            p.mark(U(1/m),V(m*(.5-s)),col,1.51)
        a,b=X(20),Y(.327+i*.027)
        p.mark(a,b,col,1.7)
        p.text(a+7,b,label,'threshold',col,'l')
    p.text(U(.48),V(k+.032),r'$\gamma$','asymptote','slate')
    return p

def profiles():
    p=Plate(182)
    ticks=['0','0.2','0.4','0.6','0.8','1']
    X,Y=axes(p,26,217,(-5.7,2.7),(0,1),[-5,-4,-3,-2,-1,0,1,2],ticks,'Logarithmic area terms',r'Spin $s=a/M$')
    U,V=axes(p,265,448,(.48,.81),(0,1),['0.5','0.6','0.7','0.8'],ticks,'Scaled axial solution',r'Spin $s=a/M$')
    rows=[data['arc',i] for i in range(129)]
    for j,c in [(2,'navy'),(3,'red'),(8,'navy'),(9,'red')]:
        f,g=(X,Y) if j<4 else (U,V)
        pts=[(f(r[0]),g(r[j])) for r in rows]
        if j==3:
            p.mark(*pts[0],c,2)
            pts[0]=(X(0),Y(rows[0][2]-2))
        p.line(pts,c,1.25)
        if j==3:p.mark(*pts[0],c,2.1,True)
    p.text(X(.60),Y(1.47),r'$c_{\rm loc}$',color='navy')
    p.text(X(.67),Y(-2.2),r'$c_A$',color='red')
    p.text(X(.07),Y(-5.24),'singlet',color='red',anchor='l')
    p.text(U(.37),V(.726),r'Equator $x=0$','polar cosine','navy')
    p.text(U(.59),V(.555),r'Pole $x=1$','polar cosine','red')
    p.mark(U(1),V(rows[-1][8]),'navy',2.2,True)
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
        for name,plot in [('finite',finite()),('sequence',sequence()),('profiles',profiles())]:
            pdf=plot.pdf(Path(work),env,name)
            dest=FIGS/(name+'.pdf')
            if args.check: require(dest.read_bytes()==pdf,dest)
            else: dest.write_bytes(pdf)
            records[name]=dict(sha256=hashlib.sha256(pdf).hexdigest(),labels=plot.labels)
            print(name,records[name]['sha256'])
        out=json.dumps(records,indent=2,sort_keys=True)+'\n'
        if args.check: require((FIGS/'labels.json').read_text()==out,'figure labels')
        else: (FIGS/'labels.json').write_text(out)
