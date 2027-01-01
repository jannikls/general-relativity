"""Generate three standalone vector plots. Run in a new directory."""
from math import log10
from pathlib import Path
import sys
intro=r'''\documentclass[10pt]{article}
\usepackage[paperwidth=458pt,paperheight=196pt,margin=0pt]{geometry}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{wine}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\pagestyle{empty}
\setlength{\parindent}{0pt}
\begin{document}
\begin{tikzpicture}[x=1pt,y=1pt,line join=round,line cap=round,
every node/.style={inner sep=1pt,text=slate},axis/.style={slate,line width=.65pt},
gridline/.style={slate!23,line width=.35pt}]
\path[use as bounding box] (0,0) rectangle (456,193);
\begin{pgfinterruptboundingbox}
'''
post=r'''\end{pgfinterruptboundingbox}
\end{tikzpicture}
\end{document}
'''
def write(name):
 Path(name+'.tex').write_text('\\pdfcompresslevel='+str(dict(bands=1,orbit=2,transport=0)[name])+'\n'+intro+'\n'.join(lines)+post)
 lines.clear()
lines=[]
def node(x,y,t,k=''):
 lines.append(fr'\node[{k}] at ({x:.4f},{y:.4f}) {{{t}}};')
def path(style,pts):
 lines.append(r'\draw['+style+'] '+' -- '.join(f'({x:.5f},{y:.5f})' for x,y in pts)+';')
def curve(style,pts):
 path(style+',line width=1.15pt',pts)
def frame(x,y,w,h,xt,yt,xtitle):
 for t,l in yt:
  path('gridline',[(x,y+h*t),(x+w,y+h*t)])
  node(x-5,y+h*t,'$'+l+'$','anchor=east')
 for t,l in xt:
  path('axis',[(x+w*t,y-3),(x+w*t,y)])
  node(x+w*t,y-11,'$'+l+'$')
 path('axis',[(x,y+h),(x,y),(x+w,y)])
 node(x+w/2,7,xtitle)
unit=[(0,'0'),(.5,'1/2'),(1,'1')]
two=[(0,'0'),(.5,'1'),(1,'2')]
node(111,182,r'\textbf{Outgoing characteristics}', 'text=navy')
node(354,182,r'\textbf{Normalized densities}', 'text=navy')
frame(33,38,172,126,two,two,r'Initial and evolved radius $X$')
node(8,101,r'Time $T$','rotate=90')
for y in (.22,.32,.4,.5,.65,1,1.35,1.65):
 x1=2 if 1/y-2<=.5 else 1/(1/y-2)
 xs=[y+(x1-y)*i/120 for i in range(121)]
 curve('wine' if y==1 else 'navy!86',[(33+86*x,38+63*(1/y-1/x)) for x in xs])
path('slate,dashed,line width=.8pt',[(33,101),(205,101)])
frame(264,38,178,126,unit,[(k/5,str(k)) for k in range(6)],r'Rescaled foot $u=yV/2$')
u=[j/180 for j in range(181)]
for i,(c,t) in enumerate([('wine,dashed',r'$5u^4$'),('navy',r'$20u^3(1-u)$')]):
 curve(c,[(264+178*x,38+126*(x**4 if i==0 else 4*x**3*(1-x))) for x in u])
 curve(c,[(277,149-17*i),(298,149-17*i)])
 node(304,149-17*i,t,'anchor=west')
write('transport')
frame(47,39,391,123,[((k+3)/6,'1' if k==0 else '10^{'+str(k)+'}') for k in range(-3,4)],unit,r'Cut time relative to shift $v/v_0$')
node(9,100,r'Fraction','rotate=90')
path('slate!55,dotted,line width=.85pt',[(242.5,39),(242.5,162)])
for i,(c,t,p) in enumerate([('navy','Remaining',60),('wine','Already crossed',173),('slate,dashed','Ratio to unshifted tail',306)]):
 curve(c,[(p,182),(p+25,182)])
 node(p+30,182,t,'anchor=west')
 def f(a):
  x=10**(6*a-3)
  return [(1+x)**-7,1-(1+x)**-7,(x/(1+x))**7][i]
 curve(c,[(47+391*j/360,39+123*f(j/360)) for j in range(361)])
write('orbit')
r=Path(sys.argv[1]).read_text().split('extension-base.txt extension from v=102400\n')[1].splitlines()[1:10]
points=[[float(x) for x in row.split()[:4]] for row in r]
if [a[0] for a in points]!=[800*2**i for i in range(9)]: raise ValueError('grid')
frame(56,39,382,121,[(k/8,str(k)) for k in range(9)],[(k/3,r'10^{'+str(k-4)+'}') for k in range(4)],r'Band index $k$ with left cut $800\cdot 2^k M$')
node(10,98,r'$1-$ ratio','rotate=90')
path('slate!75,dotted,line width=.9pt',[(56+382*6.5/8,39),(56+382*6.5/8,160)])
for i,(c,t,p) in enumerate([('slate,densely dotted','Field',68),('wine,dashed','Primitive',184),('navy','Band flux',311)]):
 curve(c,[(p,182),(p+28,182)])
 node(p+34,182,t,'anchor=west')
 def mark(x,y):
  op=[r'circle[radius=2.1pt]',r'++(0,2.5) -- ++(2.4,-4.2) -- ++(-4.8,0) -- cycle',r'++(-2,-2) rectangle ++(4,4)'][i]
  lines.append(fr'\draw[{c.split(",")[0]},line width=.8pt,fill='+('navy' if i==2 else 'white')+f'] ({x},{y}) '+op+';')
 pts=[(56+382*j/8,39+121*(log10(1-a[i+1])+4)/3) for j,a in enumerate(points)]
 curve(c,pts[:7]);curve(c,pts[7:])
 for x,y in pts+[(p+14,182)]:mark(x,y)
node(274,147,'Three modes')
node(398,147,'Two modes')
write('bands')
