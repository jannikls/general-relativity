"""Produce three vector figures with pdfLaTeX, using only saved rows."""
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import shutil
base=Path(__file__).resolve().parent
def read(name):
    with (base/(name+'.csv')).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
navy=".078 .188 .361"
red=".549 .176 .098"
slate=".29 .333 .408"
grid=".82 .85 .88"
def init():
    global code
    code=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,xcolor}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\definecolor{ink}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{stone}{RGB}{74,85,104}
\begin{document}
\pdfpagewidth=460bp \pdfpageheight=168bp
\pdfhorigin=0pt \pdfvorigin=0pt
\unitlength=1bp
\setbox0=\hbox{\color{stone}\small\begin{picture}(460,168)"""]
def put(x,y,label,anchor=''):
    code.append(r'\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}'%(x,y,anchor,label))
def draw(ops):
    code.append(r'\put(0,0){\pdfliteral{q '+ops+' Q}}')
def line(points,color,width=1,dash=''):
    path=" ".join("%.3f %.3f %s"%(x,y,'l' if i else 'm') for i,(x,y) in enumerate(points))
    draw("%s RG %.2f w 1 J 1 j [%s] 0 d %s S"%(color,width,dash,path))
def point(x,y,col,square):
    if square:
        draw("%s rg %.3f %.3f 3.8 3.8 re f"%(col,x-1.9,y-1.9))
    else:
        draw("%s rg %.3f %.3f m %.3f %.3f l %.3f %.3f l %.3f %.3f l h f"%(col,x-2.65,y,x,y-2.65,x+2.65,y,x,y+2.65))
def axes(panel,title,ticks,bounds,baseline=0,temporal=False):
    left=30+panel*233
    right=left+188
    lo,hi=bounds
    xticks=range(0,97,24) if temporal else range(0,13,3)
    X=lambda x:left+188*x/xticks[-1]
    Y=lambda y:31+104*(y-lo)/(hi-lo)
    put(left-1,156,r'\color{ink}\textbf{('+('b' if panel else 'a')+r')}\enspace '+title,'l')
    for y in ticks:
        line([(left,Y(y)),(right,Y(y))],slate if y==baseline else grid,.65 if y==baseline else .4)
        put(left-5,Y(y),'$%g$'%y,'r')
    line([(left,135),(left,31),(right,31)],slate,.75)
    for x in xticks:
        line([(X(x),31),(X(x),28)],slate,.7)
        put(X(x),20,'$%d$'%x)
    put(left+94,6,'Areal time $t$' if temporal else 'Spatial label $x$')
    def plot(data,key,color,legend,offset=0,second=False,probe=False):
        pts=[(X(r['t' if temporal else 'x']),Y(key(r))) for r in data]
        assert all(31<=y<=135 for x,y in pts)
        if not temporal:pts.append((right,pts[0][1]))
        if probe:
            line([(X(1.5),31),(X(1.5),135)],slate,.7,'1 2')
            point(*pts[len(data)//8],red,False)
        dash='3 2' if second else ''
        line(pts,color,1.05,dash)
        if temporal:
            for a,b in pts:point(a,b,color,second)
        x=left+offset
        line([(x,143),(x+14,143)],color,1.1,dash)
        if temporal:point(x+7,143,color,second)
        put(x+19,143,r'\footnotesize '+legend,'l')
    return plot
def save(name):
    code.append(r'\end{picture}}\shipout\box0\end{document}')
    with TemporaryDirectory() as d:
        path=Path(d)/'plot.tex'
        path.write_text('\n'.join(code)+'\n')
        p=subprocess.run(['pdflatex','-halt-on-error','-interaction=nonstopmode','plot.tex'],cwd=d,stdout=subprocess.PIPE,text=True)
        if p.returncode or any(w in p.stdout.lower() for w in ['warning','overfull','underfull']):
            raise RuntimeError(p.stdout)
        shutil.copyfile(path.with_suffix('.pdf'),name+'.pdf')
init()
data=read('wave')
plot=axes(0,'Shape response',[-6,-3,0,3,6],(-6,6))
plot(data,lambda r:1000*r['dP'],navy,r'$10^3\,\delta P$')
plot(data,lambda r:1000*r['dQ'],red,r'$10^3\,\delta Q$',92,True)
plot=axes(1,'Logarithmic speed response',[-.15,-.1,-.05,0,.05,.1],(-.15,.1))
plot(data,lambda r:r['dell'],navy,r'$\delta\ell$, unit mass')
plot(data,lambda r:0,red,r'massless',105,True)
save('waves')
init()
fine=read('fine')
pair=[r for r in read('independent') if r['n']==2 and r['N']==768]
plot=axes(0,'Squared expansion, $10^3(B_1-1)$',[-12,-8,-4,0,4],(-14,5),temporal=True)
plot(fine,lambda r:1000*(r['B']-1),navy,'three pulses')
plot(pair,lambda r:1000*(r['B']-1),red,'two pulses',95,True)
plot=axes(1,'Terms in the three-pulse comparison',[-4,0,4,8,12,16],(-4,18),temporal=True)
plot(fine,lambda r:1000*r['Jensen'],navy,r'$10^3\,\mathcal{J}$')
plot(fine,lambda r:2000*r['delta'],red,r'$10^3\,(2\Delta)$',90,True)
save('samples')
init()
data=read('slice')
plot=axes(0,'Squared expansion',[-20,-15,-10,-5,0,5],(-22,5))
plot(data,lambda r:1000*(r['B']-1),navy,r'$10^3(B_1-1)$',probe=True)
plot=axes(1,'Kretschmann scalar',[0,1,2,3,4],(0,4),1)
plot(data,lambda r:r['Kratio'],navy,r'$\langle\mathcal K\rangle/\mathcal K_{\rm sc}$',probe=True)
save('locations')
