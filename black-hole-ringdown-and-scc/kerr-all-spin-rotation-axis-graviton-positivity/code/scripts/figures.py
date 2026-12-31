from fractions import Fraction
import csv, subprocess
from pathlib import Path
C=list(csv.reader(open("data/cover.csv")))[1:]
def start(h):
    global lines
    lines=[r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}\usepackage{mathpazo,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{wine}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\definecolor{mist}{RGB}{230,235,241}
\pagestyle{empty}\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,draw=navy,text=navy, line width=0.9pt, font=\small]
\path[use as bounding box] (0,0) rectangle (490,"""+str(h)+");"]
def put(x,y,s,opt=''):
    lines.append(r'\node[inner sep=0pt,'+opt+f'] at ({x:.3f},{y:.3f})'+'{'+s+'};')
def draw(x,y,x1,y1,opt=''):
    lines.append(r'\draw['+opt+f'] ({x:.3f},{y:.3f}) -- ({x1:.3f},{y1:.3f});')
def rect(x,y,u,v,col):
    lines.append(r'\fill['+col+f'] ({x:.3f},{y:.3f}) rectangle ({u:.3f},{v:.3f});')
def finish(name):
    lines.append(r"""\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\ht0\advance\pdfpageheight by\dp0
\hoffset=-1in\voffset=-1in\shipout\box0
\end{document}""")
    Path(name+'.tex').write_text('\n'.join(lines))
    with open(name+'.txt','w') as f:subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',name],stdout=f,check=True)
    Path(name+'.pdf').replace('results/'+name+'.pdf')
S=1580/6341; T=12/37
start(166)
def dot(x,y,c,closed):
    lines.append(r'\draw['+c+',fill='+ (c if closed else 'white')+f'] ({x},{y}) circle (2.65pt);')
x=lambda a: 104+365*a
rect(x(S),87,x(T),147,'mist')
put(3,154,r'\textbf{A}\quad Spin domain', 'anchor=west')
put(469,154,'dimensionless spin $a$','anchor=east,text=slate')
for y,s,a,b,col in [(130,'Both poles',0,T,'navy'),(104,'All latitudes',S,1,'wine')]:
    put(4,y,s,'anchor=west,text='+col)
    draw(x(0),y,x(1),y,'mist')
    draw(x(a),y,x(b),y,col+',line width=2pt')
    dot(x(a),y,col,a!=0);dot(x(b),y,col,b!=1)
for a,v,y in [(0,'0',117),(S,'1580/6341',91),(T,'12/37',141),(1,'1',91)]:
    put(x(a),y,'$'+v+'$')
put(3,67,r'\textbf{B}\quad Overlap','anchor=west')
put(469,67,r'width $17632/234617$','anchor=east,text=slate')
z=lambda a:104+365*(a-.24)/(.33-.24)
rect(z(S),25,z(T),53,'mist')
for r in C[28:]:
    a,b=map(lambda w:float(Fraction(w)),r[1:3])
    draw(z(a),42,z(b),42,'navy,line width=1.6pt')
    draw(z(a),39,z(a),45)
draw(z(T),39,z(T),45)
draw(z(S),30,z(.33),30,'wine,->,line width=1.6pt')
draw(z(S),21,z(S),54,'wine,densely dashed')
dot(z(S),30,'wine',True)
put(4,42,'Polar cells','anchor=west')
put(4,30,'Inherited bound','anchor=west,text=wine')
for a,s in [(.245,'49/200'),(.27,'0.27'),(.30,'0.30'),(T,'12/37')]:put(z(a),52,'$'+s+'$')
put(z(S),11,'$1580/6341$','text=wine')
put(z(.25)+3,24,'$1/4$','anchor=west')
finish('domain')
start(247)
x=lambda a:40+430*a/T
y=lambda b:31+1170*b
for k in range(7):
    j=.025*k
    draw(40,y(j),470,y(j),'mist')
    put(33,y(j),f'{j:.3f}','anchor=east')
for a in [0,.05,.1,.15,.20,.25,.30]:
    draw(x(a),28,x(a),31)
    put(x(a),20,f'{a:.2f}')
put(255,6,r'dimensionless spin $a$')
for a in [.20,.27,S]:draw(x(a),31,x(a),210,'slate,densely dotted')
for i,col,tag,style,pos in [(3,'navy','gain floor','',41),(4,'slate','sum of loss ceilings',',dashed',161),(6,'wine','net floor',',line width=1.25pt',350)]:
    draw(pos,235,pos+21,235,col+style)
    put(pos+26,235,tag,'anchor=west,text='+col)
    path=[]
    for r in C:
        v=(int(r[i])+(int(r[5]) if i==4 else 0))/1e9
        a,b=[float(Fraction(w)) for w in r[1:3]]
        path+=['(%.3f,%.3f)'%(x(z),y(v)) for z in [a,b]]
    lines.append(r'\draw['+col+style+'] '+' -- '.join(path)+';')
draw(40,31,470,31)
put(x(S),218,'join','text=slate')
put(x(.195),60,'row $19$','anchor=east,text=wine')
draw(x(.195)-1,66,x(.195),y(.042749097)-4,'wine,->')
put(x(.27)+6,217,'finer panels','anchor=west,text=slate')
finish('bounds')
start(261)
x=lambda u:40+(u-.30)*222
y=lambda a:29+a*602
p=Path('logs/A/angular/256')
rows=[];last=None
for line,g in zip(open(p/'index.txt'),open(p/'gain.txt'),strict=True):
    i,f,a,b,u,v,_=line.split()
    if int(f)!=int(int(i)>=34):continue
    status='wine' if g.startswith('fail') else ('navy' if float(g.split()[0])>0 else 'mist')
    a,b,u,v=map(lambda w:float(Fraction(w)),(a,b,u,v))
    if last==(a,b,u,status): rows[-1][3]=v
    else:rows.append([a,b,u,v,status])
    last=(a,b,v,status)
for a,b,u,v,c in rows:rect(x(u),y(a)+.21,x(v),y(b)-.21,c)
for a in (0,.05,.1,.15,.2,.25,.3,T):
    draw(36,y(a),39,y(a))
    put(32,y(a),'$12/37$' if a==T else f'{a:.2f}','anchor=east')
for u in (.30,.6,.9,1.2,1.5,1.8,2.1,2.22):
    draw(x(u),24,x(u),28)
    put(x(u),17, f'{u:.2f}')
for a in (.20,.27):draw(40,y(a),467,y(a),'white,line width=1pt')
for pos,col,key in [(40,'navy','credited'),(157,'mist','no positive lower bound'),(344,'wine','radial test failed')]:
    rect(pos,244,pos+13,251,col)
    put(pos+18,247.5,key,'anchor=west')
put(256,5,r'scaled frequency $u=a^2\omega$')
put(16,235,r'$a$')
finish('panels')
