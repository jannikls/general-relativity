"""Write three vector figures as pdfLaTeX source. Run from the package root."""
from pathlib import Path
from math import sqrt,log,log10,atan,sin,cos,pi
from fractions import Fraction
import json
base=Path("plots")
navy="0.078 0.188 0.361"
brick="0.549 0.176 0.098"
slate="0.290 0.333 0.408"
grid="0.83 0.85 0.88"
def init(width,height):
    global out
    out=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,xcolor}
\usepackage[paperwidth=%dbp,paperheight=%dbp,margin=0bp]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\fontsize{9}{10}\selectfont\setlength{\unitlength}{1bp}
\noindent\begin{picture}(%d,%d)"""%(width,height,width,height-2)]
def done(name):
    (base/(name+'.tex')).write_text("\n".join(out)+r"\end{picture}\end{document}")
def literal(s):out.append(r'\put(0,0){\pdfliteral{q '+s+' Q}}')
def line(points,color=navy,w=1,dash=''):
    p=" ".join("%.3f %.3f %s"%(x,y,'l' if i else 'm') for i,(x,y) in enumerate(points))
    literal(f'{color} RG {w} w 1 J 1 j {dash} {p} S')
def label(x,y,t,align='',col=slate):
    out.append(r'\put(%.3f,%.3f){\makebox(0,0)[%s]{\color[rgb]{%s}%s}}'%(x,y,align,col.replace(' ',','),t))
def dot(x,y,c=brick):
    pts=[(x+2.2*cos(k*pi/9),y+2.2*sin(k*pi/9)) for k in range(19)]
    literal(c+" rg "+" ".join("%.3f %.3f %s"%(a,b,'l' if i else 'm') for i,(a,b) in enumerate(pts))+" f")
def frame(origin,width,height,xrange,yrange,xticks,yticks,xlabel):
    ox,oy=origin
    def point(x,y):
        return ox+width*(x-xrange[0])/(xrange[1]-xrange[0]),oy+height*(y-yrange[0])/(yrange[1]-yrange[0])
    for y,t in yticks:
        a,b=point(xrange[0],y)
        line([(ox,b),(ox+width,b)],grid,.35);label(ox-5,b,'$'+t+'$','r')
    for x,t in xticks:
        a,b=point(x,yrange[0])
        line([(a,b),(a,b-3)],slate,.6);label(a,b-10,'$'+t+'$')
    line([(ox,oy+height),(ox,oy),(ox+width,oy)],slate,.7)
    label(ox+width/2,oy-24,xlabel)
    return point
def ticks(values):return [(v,str(v)) for v in values]
init(224,175)
pt=frame((25,31),189,132,(0,1),(0,.5),ticks([0,.2,.4,.6,.8,1]),ticks([0,.1,.2,.3,.4,.5]),r'Squared charge $z$')
label(5,94,'$j$')
for row in (base/'partition.txt').read_text().splitlines():
    k,*nums=row.split()
    a,b,u,v=[float(Fraction(t)) for t in nums]
    x,y=pt(a,u);X,Y=pt(b,v)
    fill,stroke=('0.815 0.868 0.936','0.37 0.48 0.63') if k=='IMCF' else ('0.964 0.869 0.826','0.67 0.39 0.30')
    literal(f'{fill} rg {stroke} RG 0.22 w {x:.4f} {y:.4f} {X-x:.4f} {Y-y:.4f} re B')
arc=[pt(sin(i*pi/400),.5*cos(i*pi/400)) for i in range(201)]
literal("1 g "+" ".join("%.3f %.3f %s"%(x,y,'l' if i else 'm') for i,(x,y) in enumerate(arc+[(216,166),(25,166)]))+" f")
line(arc,slate,1.05)
line([(25,163),(25,31),(214,31)],slate,.7)
label(82,80,r'\textbf{Weak flow}',col=navy)
label(79,136,r'\textbf{BKS}',col=brick)
label(182,150,r'$z^2+4j^2=1$')
line([(170,143),pt(.698,.5*sqrt(1-.698**2))],slate,.6)
done("branch")
init(458,169)
A=frame((25,32),185,112,(-2,1),(0,.52),[(-2,'10^{-2}'),(-1,'10^{-1}'),(0,'1'),(1,'10')],ticks([0,.1,.2,.3,.4,.5]),r'Orbit radius $x$')
B=frame((259,32),187,112,(0,3.4),(0,.68),ticks([0,1,2,3,3.4]),ticks([0,.2,.4,.6]),r'Shift $S$')
label(25,157,r'\textbf{(a)}\quad Base height $H_k(x)$','l',navy)
label(259,157,r'\textbf{(b)}\quad Yield and correction','l',navy)
data=json.loads(Path('weights/full.json').read_text())
xx=[u/1e6 for u in data['x']]
vals=[]
for k,s,_,raw in data['rows']:
    h=2e-6;c=0;U=.104
    hh=[h]
    for i in reversed(range(len(raw))):
        p=raw[i]/1e9
        b=1.00001*max(2*p*p,(2*p/(1+sqrt(1-8*U*p/(1+8*U*h)))-p)/U)
        h+=p*log(xx[i+1]/xx[i]); c+=b*log(xx[i+1]/xx[i]);hh.append(h)
    vals.append((k/1e3,2*((s/1e6)**2-2*h)/3,4*c/3))
    if k in (0,1260,3400):
        color,sty={0:(navy,''),1260:(brick,'[5 2] 0 d'),3400:(slate,'[1 2] 0 d')}[k]
        line([A(log10(x),y) for x,y in zip(xx,hh[::-1]) if .01<=x<=10],color,1.15,sty)
        y={0:131,1260:117,3400:103}[k]
        line([(145,y),(162,y)],color,1.15,sty);label(167,y,'$S='+str(k/1000 if k else 0)+'$','l',color)
line([B(i/100,.64015/(1+.505*i/100)) for i in range(341)],navy,1.0)
line([B(s,c) for s,b,c in vals],brick,1,'[4 2] 0 d')
for s,b,c in vals:dot(*B(s,b),navy)
label(386,124,r'$\frac{2}{3}(s_k^2-2H_k(0))$',col=navy)
label(389,59,r'$4C_k(0)/3$',col=brick)
done('profiles')
init(458,169)
A=frame((36,32),178,111,(0,1),(.964,1.001),ticks([0,.25,.5,.75,1]),ticks([.965,.97,.98,.99,1]),r'Charge $q$')
B=frame((260,32),185,111,(-11,-3),(.61,1.01),[(i,'10^{%d}'%i) for i in (-11,-9,-7,-5,-3)],ticks([.64,.7,.8,.9,1]),r'Spin $j$')
label(36,157,r'\textbf{(a)}\quad Limiting lower coefficient','l',navy)
label(260,157,r'\textbf{(b)}\quad Uniform lower envelope','l',navy)
def G(q):return 3*(1+q*q)/(2*q*q)*(1-atan(sqrt(2)*q)/(sqrt(2)*q)) if q else 1
q=.726901455009576;g=G(q)
line([A(i/300,G(i/300)) for i in range(301)],navy,1.25)
dot(*A(q,g));label(149,85,r'$G(q)$',col=navy)
label(76,51,r'$q_{\min}\simeq 0.727$',col=brick)
line([(105,47),(155,36)],brick,.6)
line([B(-11,g),B(-3,g)],slate,.75,'[2 2] 0 d')
cut=1.5*log10((g-.64015)/400)
line([B(-11+8*i/500,g-400*10**(2*(-11+8*i/500)/3)) for i in range(501) if -11+8*i/500<cut]+[B(cut,.64015)],navy,1.2)
line([B(cut,.64015),B(-3,.64015)],brick,1.3)
label(332,96,r'$G_{\min}-400j^{2/3}$',col=navy)
label(388,49,r'$0.64015$',col=brick)
done("spin")
