"""Write three self-contained Palatino picture environments for pdfLaTeX."""
import csv,json,re
from pathlib import Path
from math import log10,pi
def read(name):return list(csv.DictReader(open('results/'+name+'.csv')))
rows=read('frequencies')[:14]
interval=Path('receipts/interval.txt').read_text()
cases=[[float(v) for v in re.findall(r'\[([^ ]+) ',s)] for s in interval.splitlines() if s.startswith('bin ')]
ratios=[float(v) for v in re.findall(r'floor ratio \d+ \[([^ ]+)',interval)]
fits=json.load(open('results/fits.json'))
query=json.load(open('results/window.json'))
navy='.078 .188 .361'; red='.549 .176 .098'; slate='.290 .333 .408'
soft='.84 .88 .92'; tint='.914 .943 .969'; pale='.56 .65 .75'
def start(h):
    global paths,labels,height
    height=h; paths=[];labels=[]
def line(pts,c=navy,w=1,dash='',fill=False):
    a=' '.join(f'{x:.3f} {y:.3f} '+('l' if i else 'm') for i,(x,y) in enumerate(pts))
    paths.append(f'q {c} RG {c} rg {w} w [{dash}] 0 d {a} '+('h f' if fill else 'S')+' Q')
def box(x,y,a,b,c):line([(x,y),(a,y),(a,b),(x,b)],c,fill=True)
def dot(x,y,c=navy,r=2):
    k=.552285*r
    p=f'q {c} rg {x+r:.3f} {y:.3f} m '
    for a in [[(r,k),(k,r),(0,r)],[(-k,r),(-r,k),(-r,0)],[(-r,-k),(-k,-r),(0,-r)],[(k,-r),(r,-k),(r,0)]]:
        p+=' '.join(f'{x+u:.3f} {y+v:.3f}' for u,v in a)+' c '
    paths.append(p+'f Q')
def label(x,y,t,pos='c',font='small',c='ink'):
    labels.append(r'\put(%.3f,%.3f){\makebox(0,0)[%s]{\color{%s}\%s %s}}'%(x,y,pos,c,font,t))
def save(name):
    header=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,xcolor,amsmath}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{ink}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}

\setlength\unitlength{1bp}\pagestyle{empty}
\begin{document}
\pdfpagewidth=456bp\pdfpageheight=%dbp
\pdfhorigin=0pt\pdfvorigin=0pt
\shipout\hbox{\begin{picture}(456,%d)
\put(0,0){\pdfliteral{q 1 J 1 j
"""%(height,height)
    Path(name+'.tex').write_text(header+'\n'.join(paths)+'\nQ}}\n'+'\n'.join(labels)+r"""
\end{picture}}
\end{document}
""")
def axes(left,bottom,w,h,x0,x1,y0,y1,xt,yt,xlabel,heading):
    X=lambda u:left+w*(u-x0)/(x1-x0)
    Y=lambda v:bottom+h*(v-y0)/(y1-y0)
    for t,s in yt:
        line([(left,Y(t)),(left+w,Y(t))],soft,.45)
        label(left-6,Y(t),'$'+str(s)+'$','r')
    for t,s in xt:
        line([(X(t),bottom),(X(t),bottom-3)],slate,.6)
        label(X(t),bottom-11,'$'+str(s)+'$')
    line([(left,bottom+h),(left,bottom),(left+w,bottom)],slate,.7)
    label(left+w/2,bottom-27,xlabel)
    label(left,bottom+h+13,r'\textbf{'+heading+'}','l','normalsize')
    return X,Y
def ticks(v):return [(u,u) for u in v]
def logs(v):return [(u,'10^{%s}'%u) for u in v]
def key(x,y,c,text,dash=''):
    line([(x,y),(x+18,y)],c,1.15,dash)
    label(x+23,y,text,'l')
start(280)
key(40,269,slate,'HD median and central 95\\%')
key(193,269,navy,'Hard cutoff')
key(282,269,red,'MD with low edge power','4 2')
X,Y=axes(37,131,410,106,.5,14.5,-11.6,-6.4,[],logs(range(-11,-6)),'',r'(a) \quad Energy density $h^2\Omega_i$')
A,B=axes(37,35,410,61,.5,14.5,-.05,1.05,ticks(range(1,15)),'','Fourier bin $i$',r'(b) \quad Marginal cumulative probability')
for v,s in [(0,'0'),(.5,'0.5'),(1,'1')]:label(31,B(v),'$'+s+'$','r')
box(A(.5),B(.025),A(14.5),B(.975),tint)
for v in (.025,.975):line([(A(.5),B(v)),(A(14.5),B(v))],pale,.7,'2 2')
for i,r in enumerate(rows,1):
    y=lambda k:Y(log10(float(r['q'+k])))
    line([(X(i),y('025')),(X(i),y('975'))],pale,1)
    for t in ['025','975']:line([(X(i)-3,y(t)),(X(i)+3,y(t))],slate,.8)
    box(X(i)-1.9,y('500')-1.9,X(i)+1.9,y('500')+1.9,slate)
    line([(A(i)-3,B(cases[i-1][1])),(A(i)+3,B(cases[i-1][3]))],pale,.7)
    dot(A(i)-3,B(cases[i-1][1]),navy,2.1)
    dot(A(i)+3,B(cases[i-1][3]),red,2.1)
for j,c,d in [(0,navy,''),(2,red,'4 2')]:
    line([(X(i),Y(log10(v[j]))) for i,v in enumerate(cases,1)],c,1.2,d)
label(X(8)+12,B(.11),'miss','l','footnotesize','rust')
save('bands')
start(211)
X,Y=axes(34,39,176,139,.4,9.6,3.35,6,ticks([]),logs([4,5,6]),'Gauge parameter $N$',r'(a) \quad Inverse duration $\beta/H_*$')
line([(X(.4),Y(log10(4000))),(X(9.6),Y(log10(4000)))],red,.9,'4 2')
label(X(1),Y(log10(4000))+8,'4000','l','small','rust')
for i,r in enumerate(read('lattice'),1):
    x=X(i); y=Y(log10(float(r['beta_H'])))
    label(x,28,r['N'])
    line([(x,Y(3.35)),(x,y)],pale,.9)
    if i<9: dot(x,y,navy,2.55)
    else:box(x-2.5,y-2.5,x+2.5,y+2.5,red)
label(208,119,'extrapolation','r','footnotesize','rust')
line([(186,112),(X(9),Y(log10(4242.9))+5)],red,.6)
X,Y=axes(261,39,184,139,0,31,-6.3,.35,ticks([1,5,10,15,20,25,30]),logs([0,-2,-4,-6]),'Fourier bin $i$',r'(b) \quad Upper bound / grid floor')
line([(X(0),Y(0)),(X(31),Y(0))],red,.85,'4 2')
label(X(30),Y(0)-10,'KDE support starts here','r','small','rust')
pts=[(X(i),Y(log10(v))) for i,v in enumerate(ratios,1)]
line(pts,navy,.85)
for a,b in pts:dot(a,b,navy,1.55)
label(X(3),Y(-2.44),r'$\leq 0.001132$','l')
save('duration')
start(218)
n0,n1=query['hard_all14_tilt_before_budget']
pivot=299792458/(40*pi*3.0856775814913673e22)
def bounds(n):
    k=[2.1e-9*(float(u['f_Hz'])/pivot)**n*float(u['transfer']) for u in rows]
    low=max([1e-24]+[float(u['q025'])/v for u,v in zip(rows,k)])
    high=min([.036]+[float(u['q975'])/v for u,v in zip(rows,k)])
    return low,high
def width(n):return log10(bounds(n)[1]/bounds(n)[0])
X,Y=axes(31,40,178,142,1,3.25,0,1.2,ticks([1,1.5,2,2.5,3]),ticks([0,.3,.6,.9,1.2]),r'Tensor tilt $n_T$',r'(a) \quad Allowed width in $\log_{10} r$')
pts=[(X(n),Y(width(n))) for n in [n0+(n1-n0)*j/400 for j in range(401)]]
line(pts,tint,fill=True);line(pts,navy,1.15)
line([(X(2.25),Y(0)),(X(2.25),Y(width(2.25)))],red,.85,'3 2')
dot(X(2.25),Y(width(2.25)),red,2.6)
label(X(2.25)+6,Y(width(2.25))+8,'2.25','l','small','rust')
X,Y=axes(253,40,192,142,20,170,0,4,ticks([30,60,90,120,150]),ticks([0,1,2,3,4]),r'Hard edge $E$ (nHz)',r'(b) \quad $10^{12}r$ at $n_T=2.25$')
l,h=[v*1e12 for v in bounds(2.25)]
edge=float(rows[-1]['f_Hz'])*1e9
def crit(r):return pivot*1e9*(1e12/(2.1e-9*r))**(1/2.25)
def cap(f):return 1e12/(2.1e-9*(f*1e-9/pivot)**2.25)
def arc(a,b):return [(X(t),Y(cap(t))) for t in [a+(b-a)*j/100 for j in range(101)]]
line([(X(edge),Y(l)),(X(edge),Y(h))]+arc(crit(h),crit(l)),tint,fill=True)
for v in (l,h):line([(X(edge),Y(v)),(X(170),Y(v))],navy,1,'4 2' if v==h else '')
line([(X(edge),Y(l)),(X(edge),Y(h))],navy,1)
line(arc(crit(4),170),red,1.1)
label(X(125),Y(2.37),r'$P_T(E)=1$','c','small','rust')
dot(X(query['examples'][0]['edge']*1e9),Y(1.35),red,2.7)
label(X(40),Y(1.35),'witness','l','small','rust')
label(X(155),Y(3.33),'marginal ceiling','r')
save('window')
