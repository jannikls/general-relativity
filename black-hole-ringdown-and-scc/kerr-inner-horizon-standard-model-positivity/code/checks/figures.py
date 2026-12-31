"""From the package root run python3 checks/figures.py, then pdflatex on each output."""
from pathlib import Path
import math
rows=[l.split() for l in Path('records/tables.txt').read_text().splitlines()]
cmd=[]
def add(s):cmd.append(s)
def start(h):
 cmd.clear()
 add(r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{ink}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{gray}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,line join=round,line cap=round,
 every node/.style={inner sep=0pt,font=\small,text=gray}]
""")
 add(r'\path[use as bounding box] (0,0) rectangle (470,%s);'%h)
def save(n):
 add(r"""\end{tikzpicture}}
\pdfhorigin=0pt\pdfvorigin=0pt
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\shipout\box0
\end{document}""")
 Path(n+'.tex').write_text('\n'.join(cmd)+'\n')
def line(points,style='gray!50,thin'):
 add(r'\draw[%s] '%style+' -- '.join('(%.4f,%.4f)'%p for p in points)+';')
def label(x,y,s,opt=''):
 add(r'\node[%s] at (%.3f,%.3f) {%s};'%(opt,x,y,s))
def dot(x,y,c,size=2):
 add(r'\fill[%s] (%.3f,%.3f) circle (%.2fpt);'%(c,x,y,size))
def steps(edges,values,x,y,style):
 line([(x(edges[i+j]),y(a)) for i,a in enumerate(values) for j in (0,1)],style)
def legend(x,y,c,txt,opt=''):
 line([(x,y),(x+18,y)],c+',line width=1.15pt'+opt)
 label(x+23,y,txt,'anchor=west,text='+c)
start(231)
X=lambda a:40+412*(a-3740)/540
Y=lambda a:37+a*78
for v in [0,.5,1,1.5,2]:
 line([(40,Y(v)),(452,Y(v))],'gray!25,thin')
 label(32,Y(v),'$%g$'%v,'anchor=east')
for a in [3740,3800,3900,4000,4100,4200,4280]:
 line([(X(a),37),(X(a),33)])
 label(X(a),24,'$%.2f$'%(a/1000))
label(246,7,r'Kerr parameter $z=(1+\sqrt{1-a^2})/a$')
line([(40,200),(40,37),(452,37)])
line([(X(4000),37),(X(4000),202)],'gray,densely dotted')
edges=[3740,3799.0375,3866.025,3933.0125,4000,4070,4140,4210,4280]
G=[1.030387,1.037759,1.120310,1.198398,1.833891,1.913517,1.949343,1.968846]
data=[r for r in rows if r[0]=='cell']
for i,r in enumerate(data):
 a=int(r[1])
 for j,g in enumerate(G):
  lo=max(a,edges[j]);hi=min(a+20,edges[j+1])
  if hi>lo:add(r'\fill[ink!7] (%.3f,%.3f) rectangle (%.3f,%.3f);'%(X(lo),Y(int(r[5])/1e9),X(hi),Y(g)))
steps(edges,G,X,Y,'ink,line width=1.2pt')
steps(range(3740,4281,20),[int(r[5])/1e9 for r in data],X,Y,'red,line width=1pt')
steps(range(3740,4281,20),[int(r[4])/1e9 for r in data],X,Y,'gray,dashed,line width=1pt')
legend(36,219,'ink',r'$G$ lower bound')
legend(164,219,'red',r'$P$ and $3W$ loss ceiling')
legend(323,219,'gray',r'$P$ and $W$ loss ceiling',',dashed')
save('balance')
start(230)
X=lambda k:33+285*k/192
Y=lambda a:35+a*15.7
for v in [0,2,4,6,8,10]:
 line([(33,Y(v)),(318,Y(v))],'gray!25,thin')
 label(26,Y(v),'$%d$'%v,'anchor=east')
line([(33,198),(33,35),(318,35)])
for k,t in [(0,'0'),(48,r'\pi/8'),(96,r'\pi/4'),(144,r'3\pi/8'),(192,r'\pi/2')]:
 line([(X(k),35),(X(k),32)])
 label(X(k),23,'$'+t+'$')
label(175,7,r'Polar angle $\theta$')
for tag,c,k in [('credit','red',2),('sector','ink',191)]:
 values=[int(r[3])/1e6 for r in rows if r[1]==tag]
 steps(range(193),values,X,Y,c+',line width=1pt')
 dot(X(k+.5),Y(values[k]),c,2.4)
 legend(24 if k==191 else 164,216,c,r'$2\leq m\leq %s$'%('60' if k==191 else '120'))
 u=354
 high=k==2
 label(401,187 if high else 91,r'Near the pole' if high else r'Near the equator','text='+c)
 first=0 if high else 187
 base=120 if high else 24
 line([(347,base),(453,base)])
 for h in range(first,first+5):
  x=u+(h-first)*23
  y=base+(values[h]-values[k])*(32000 if high else 250)
  if h!=k:line([(x,base),(x,y)],c+'!45,line width=1pt')
  dot(x,y,c,2.6 if h==k else 1.5)
  label(x,base-9,'$%d$'%h,'font=\\footnotesize')
 label(400,165 if high else 71,r'Minimum $%.6f$'%values[k],'font=\\footnotesize,text='+c)
label(400,216,'Panel minima','text=ink,font=\\bfseries\\small')
label(400,4,'Panel index','font=\\footnotesize')
save('latitude')
start(201)
data=Path('records/levels.txt').read_text().splitlines()
for j,offset,title in [(4,43,'Optical graviton'),(2,189,'Maxwell'),(1,335,'Weyl')]:
 label(offset+60,186,title,'text=ink,font=\\small\\bfseries')
 for exponent in [0,-2,-4,-6,-8,-10]:
  y=168+exponent*13.4
  line([(offset-4,y),(offset+123,y)],'gray!28,thin')
  if j==4:label(30,y,'$10^{%d}$'%exponent,'anchor=east')
 for a in data:
  if not a.startswith('level '+str(j)+' '):continue
  k,m=map(int,a.split()[2:4]);n=(k-1+j)//2
  if n>=7:continue
  value=float(a.split('[')[1].split()[0])*m
  x=offset+20*n;y=168+13.4*math.log10(abs(value))
  line([(x,34),(x,y)],'gray!40,line width=.7pt')
  if value>0:dot(x,y,'ink',2.45)
  else:add(r'\draw[red,line width=1pt,fill=white] (%.3f,%.3f) circle (2.4pt);'%(x,y))
  label(x,23,'$%d$'%k,'font=\\footnotesize')
label(140,7,r'Signed ladder index $k$')
dot(262,7,'ink',2.45)
label(270,7,'Positive','anchor=west,text=ink')
add(r'\draw[red,line width=1pt,fill=white] (341,7) circle (2.4pt);')
label(349,7,'Negative','anchor=west,text=red')
save('ladders')
