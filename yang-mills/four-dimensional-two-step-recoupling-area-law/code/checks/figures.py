"""Write vector plots from the three numeric ledgers. Run at archive root."""
from pathlib import Path
import math,csv,re,subprocess
dest=Path("figures");dest.mkdir(exist_ok=True)
def start(h):
 global s
 s=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1bp,y=1bp,line join=round,every node/.style={inner sep=1pt,font=\small}]
""",r'\path[use as bounding box] (0,0) rectangle (480,%s);'%h]
def end(n):
 s.append(r"""\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\hoffset=-1in\voffset=-1in\shipout\box0
\end{document}""")
 (dest/(n+".tex")).write_text('\n'.join(s)+'\n')
 subprocess.run(['pdflatex','-interaction=batchmode','-halt-on-error',n+'.tex'],cwd=dest,check=True)
def line(pts,style="slate,line width=.7pt"):
 s.append(r'\draw['+style+'] '+'--'.join('(%.4f,%.4f)'%(x,y) for x,y in pts)+';')
def label(x,y,t,sty=''):
 s.append(r'\node[%s] at (%.4f,%.4f) {%s};'%(sty,x,y,t))
def point(x,y,c,shape=False,r=1.6):
 s.append(r'\fill[%s] (%.4f,%.4f)'%(c,x,y)+(r' ++(-%s,-%s) rectangle ++(%s,%s);'%(r,r,2*r,2*r) if shape else r' circle[radius=%sbp];'%r))
def panel(x,y,w,h,xt,yt,title,xlab,ylab,limits=None):
 a,b,c,d=limits or (xt[0],xt[-1],yt[0],yt[-1])
 X=lambda z:x+w*(z-a)/(b-a)
 Y=lambda z:y+h*(z-c)/(d-c)
 label(x,y+h+14,title,'anchor=west,navy,font=\\bfseries')
 for j in yt:
  line([(x,Y(j)),(x+w,Y(j))],"slate!23,line width=.5pt" if j else "slate,line width=.75pt")
  label(x-4,Y(j),'$%g$'%j,'anchor=east')
 for i in xt:
  line([(X(i),y),(X(i),y-3)])
  label(X(i),y-10,'$%g$'%i)
 line([(x,y+h),(x,y),(x+w,y)])
 label(x+w/2,y-25,xlab)
 label(x-31,y+h/2,ylab,'rotate=90')
 return X,Y
start(173)
for g,stop,low in [(2,1025049,-14),(3,2409227,-17)]:
 X,Y=panel(42+239*(g-2),33,187,115,[-14,-10,-6,-2,0] if g==2 else [-17,-12,-7,-3,0],[0,4,8,12,16],
           ('(a) SU(2)' if g==2 else '(b) SU(3)'),r'$10^6(\beta-\beta_{\rm end})$',r'$10^6(0.0543-D_{\rm up})$',(low,1,-2,17))
 path=Path('A/logs/nodeA.'+('su2' if g==2 else 'refined'))
 rows=re.findall(r'^(?:cell 2|add|reject) (\d+) (\d+) (\d+)$',path.read_text().split(' 512\n')[0],re.M)
 for a,b,z in rows:
  i,j=int(a)-stop,int(b)-stop
  if i<low or j>1 or (i==0 and j!=1):continue
  t=(54300000000-int(z))/1e6
  if -2<=t<=17:
   line([(X(i),Y(t)),(X(j),Y(t))],('navy' if j<=0 else 'rust')+',line width=1.25pt')
   point(X(j),Y(t),'navy' if j<=0 else 'rust',j>0,1.35)
end("cells")
start(184)
q=Path('B/logs/nodeA.arb').read_text().split('precision 512')[0]
X,Y=panel(42,40,186,116,[2,3,4],[0,.2,.4,.6,.8],r'(a) Small cubes',r'$L$',r'Comparison bound',(1.8,4.2,-.04,.87))
U,V=panel(284,40,187,116,[4,8,12,16,20,24],[-350,-280,-210,-140,-70,0],r'(b) Decay with size',r'$L$',r'$\log_{10}$ bound',(3.5,24.5,-350,9))
line([(X(1.8),Y(.8)),(X(4.2),Y(.8))],"slate,dashed,line width=.8pt")
for g,c in ((2,'navy'),(3,'rust')):
 vals=[(int(l),float(v)) for l,v in re.findall(r'^L (\d+) ratio \[([\de.-]+)',q.split('group '+str(g)+'\n')[1].split('group ')[0],re.M) if int(l)<=4]
 for i,a in vals:
  x=X(i+(.04 if g==3 else -.04))
  line([(x,Y(0)),(x,Y(a))],c+',line width=1pt')
  point(x,Y(a),c,g==3,2)
 from decimal import Decimal
 v=[(U(int(l)),V(float(Decimal(z).log10()))) for l,z in re.findall(r'^L (\d+) ratio \[([\de.-]+)',q.split('group '+str(g)+'\n')[1].split('group ')[0],re.M) if int(l)>=4]
 line(v,c+',line width=1pt'+(',dashed' if g==3 else ''))
 for j,(x,y) in enumerate(v):
  if j%2==0:point(x,y,c,g==3,1.35)
 label(165,105-(g-2)*14,'SU(%d)'%g,c+',anchor=west')
 point(158,105-(g-2)*14,c,g==3,1.85)
end("flux")
start(344)
rows=list(csv.DictReader(open("B/data/diagnostics.csv")))
panels=[(2,4,[1,1.4,1.8,2.2,2.6],[-4,0,4,8,12]),(3,4,[4,4.5,5,5.5,6],[-10,0,10,20,30,40]),
 (1,4,[.8,.9,1,1.1,1.2,1.3],[-4,0,4,8]),(2,5,[1.4,1.55,1.7,1.85,2],[-40,-20,0,20,40])]
for i,(g,d,xt,yt) in enumerate(panels):
 X,Y=panel(42+239*(i%2),52+155*(1-i//2),186,107,xt,yt,'(%s) %dD %s(%d)'%('abcd'[i],d,'SU' if g>1 else 'U',g),r'$\beta$',r'$\Delta$')
 sub=[a for a in rows if int(a['N'])==g and int(a['d'])==d]
 for key,col,sty in [('cold','navy',''),('hot','rust',',dashed')]:
  pts=[(X(float(r['beta'])),Y(float(r[key]))) for r in sub]
  line(pts,col+',line width=1pt'+sty)
  for a,b in pts:point(a,b,col,key=='hot',1)
for x,col,t in [(133,'navy','Identity start'),(261,'rust','Disordered start')]:
 line([(x,9),(x+18,9)],col+',line width=1pt'+(',dashed' if col=='rust' else ''))
 point(x+9,9,col,col=='rust')
 label(x+23,9,t,'anchor=west')
end("scan")

