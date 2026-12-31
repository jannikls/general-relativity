"""Run from release root. Vector plots using Python, TikZ and Palatino."""
import csv,json,math,subprocess
from fractions import Fraction
from pathlib import Path
C=list(csv.DictReader(open("data/cover.csv")))
L=json.load(open("data/ledger.json"))
def start(w,h):
 global out
 out=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=%dbp,paperheight=%dbp,margin=0bp]{geometry}
\pagestyle{empty}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\noindent\begin{tikzpicture}[x=1bp,y=1bp,inner sep=0pt,outer sep=0pt]
\path[use as bounding box] (0,0) rectangle (%d,%d);
\begin{pgfinterruptboundingbox}
"""%(w,h,w,h)]
def finish(name):
 out.append(r"\end{pgfinterruptboundingbox}\end{tikzpicture}\end{document}")
 Path("figures",name+".tex").write_text("\n".join(out))
 subprocess.run(["pdflatex","-halt-on-error","-interaction=batchmode",name+".tex"],cwd="figures",check=True)
def xy(x,y):return f"({x:.4f},{y:.4f})"
def line(x,y,r,s,style="slate!26,line width=.4pt"):
 out.append(r"\draw["+style+"] "+xy(x,y)+"--"+xy(r,s)+";")
def label(x,y,t,col="slate",align="center",size=9):
 out.append(r"\node[anchor="+align+",text="+col+"] at "+xy(x,y)+r"{\fontsize{%s}{11}\selectfont "%size+t+"};")
def dot(x,y,c="red",r=2):
 out.append(r"\fill["+c+"] "+xy(x,y)+" circle ("+str(r)+"bp);")
def block(a,b,c,d,col):out.append(r"\fill["+col+"] "+xy(a,b)+" rectangle "+xy(c,d)+";")
def stairs(rows,x,y,col,thick=1):
 pts=[]
 for a,b,v in rows:pts.extend([xy(x(a),y(v)),xy(x(b),y(v))])
 out.append(r"\draw["+col+",line width="+str(thick)+"pt,line join=round] "+"--".join(pts)+";")
def number(i):return float(Fraction(i))
start(500,196)
label(29,186,r"\textbf{(a)}\quad Uniform lower bounds by spin","navy","west",10)
label(360,186,r"\textbf{(b)}\quad Last sixteen rows","navy","west",10)
X=lambda v:30+290*(v-12/37)/(1-12/37)
Y=lambda v:30+49*(2+math.log10(v))
U=lambda v:362+(v-294.5)*7.9
block(30,30,X(135/377),172,"red!8")
for q in [.01,.1,1]:
 for a,b in [(30,320),(362,488.4)]:line(a,Y(q),b,Y(q))
 for x in [25,357]:label(x,Y(q),"$"+str(q)+"$",align="east")
for v,t in [(12/37,'12/37'),(.5,'0.5'),(.7,'0.7'),(.9,'0.9'),(1,'1')]:
 line(X(v),27,X(v),30,"slate")
 label(X(v),17,"$"+t+"$")
label(175,6,"Spin $a/M$")
label(425,6,"Row number")
for i in [295,300,305,310]:
 line(U(i),27,U(i),30,"slate")
 label(U(i),17,str(i))
for a,b in [(30,320),(362,488.4)]:
 line(a,30,a,172,"slate")
 line(a,Y(.013296),b,Y(.013296),"red,densely dashed,line width=.7pt")
rows=[(number(x["left"]),number(x["right"]),int(x["floor_micro"])/1e6)for x in C]
stairs(rows,X,Y,"navy",1.1)
stairs(rows[:10],X,Y,"red",1.15)
x=X(sum(rows[250][:2])/2)
dot(x,Y(.013296))
line(x,Y(.013296)+4,x-26,74,"red,line width=.7pt")
label(x-28,77,r"Row 251","red","east")
label(35,47,"$0.013296$","red","west")
label(60,163,"Bridge","red","west")
line(57,161,39,153,"red,line width=.7pt")
dot(320,Y(rows[-1][2]),"navy",2.3);dot(320,Y(rows[-1][2]),"white",1.45)
for credit,col in [(False,"slate"),(True,"navy")]:
 stairs([(i-.5,i+.5,(int(C[i-1]["floor_micro"])-(0 if credit else int(C[i-1]["credit_micro"])))/1e6)for i in range(295,311)],U,Y,col,1.05)
label(368,92,"With credit","navy","west")
line(405,86,446,49,"navy")
label(368,68,"Ordinary","slate","west")
line(407,64,454,34,"slate")
finish("cover")
start(250,177)
X=lambda v:24+214*(v-12/37)/(135/377-12/37)
Y=lambda v:88+19.2*v
block(X(rows[2][0]),30,X(rows[2][1]),147,"navy!6")
for i in range(-3,4):
 line(24,Y(i),238,Y(i),"slate!75" if i==0 else "slate!25,line width=.4pt")
 label(17,Y(i),"$%d$"%i,align="east")
for a,t in [(12/37,"12/37"),(1/3,"1/3"),(.345,"0.345"),(135/377,"135/377")]:
 label(X(a),19,"$"+t+"$")
 line(X(a),27,X(a),30,"slate")
line(X(1/3),30,X(1/3),147,"slate,densely dashed")
line(24,30,24,147,"slate")
stairs(rows[:10],X,Y,"navy",1.15)
stairs([(a,b,(min(g for g,h in p)-p[0][1]-r[3]-r[5]-r[6])/1e6)for (a,b,_),(r,p) in zip(rows,L)],X,Y,"red",1.05)
for a,c,t in [(23,"navy","Regional pairing"),(135,"red","Global ceiling")]:
 line(a,164,a+15,164,c+",line width=1.3pt")
 label(a+20,164,t,c,"west")
dot(X(1/3),Y(1.867073),"navy")
dot(X(1/3),Y(-.495843))
label(131,6,"Spin $a/M$")
finish("bridge")
start(500,188)
for j,loc,title in [(0,33,r"\textbf{(a)}\quad Cell at $12/37$"),(2,280,r"\textbf{(b)}\quad Cell at $1/3$")]:
 label(loc,177,title,"navy","west",10)
 r,p=L[j]
 X=lambda q:loc+12+30*q
 Y=lambda v:35+1.79*v
 for v in [0,20,40,60]:
  line(loc,Y(v),loc+207,Y(v))
  label(loc-6,Y(v),str(v),align="east")
 for q,(g,h) in enumerate(p):
  x=X(q);v=(g-r[3]-r[5]-r[6])/1e6
  block(x-6,Y(0),x+6,Y(v),"navy!23")
  block(x-6,Y(0),x+6,Y(h/1e6),"red!75")
  line(x-6,Y(v),x+6,Y(v),"navy,line width=1.1pt")
  label(x,Y(v)+8,"$%.2f$"%(v-h/1e6),"navy",size=8)
  label(x,24,["0","0.12","0.18","0.24","0.30","0.36","0.42"][q],size=8)
 label(loc+102,9,r"Lower cutoff on $|\cos\theta|$")
label(490,177,r"Net above each bar","navy","east",9)
finish("latitude")
