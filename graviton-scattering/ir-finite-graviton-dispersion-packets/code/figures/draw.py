"""Generate TeX drawings in the current directory. Run from the archive root."""
from pathlib import Path
import math,sys,re
sys.path.insert(0,'tests')
from independent import kernel,Q,h
def read(name):
    data={}
    for line in Path('evidence/'+name+'.tsv').read_text().splitlines():
        if line.startswith('#'):continue
        key,s=line.split('\t')
        data[key]=float(s.lstrip('[').split()[0])
    return data
t=read('runC-512')
band=read('band-runC')
def begin():
    global lines
    lines=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pagestyle{empty}
\begin{document}
\newbox\chart
\setbox\chart=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,font=\small,text=navy,line join=round,line cap=round]
\path[use as bounding box] (0,0) rectangle (480,199);
"""]
def add(s):lines.append(s)
def end(name):
    add(r"""\end{tikzpicture}}
\pdfpagewidth=\wd\chart
\pdfpageheight=\dimexpr\ht\chart+\dp\chart\relax
\pdfhorigin=0pt\pdfvorigin=0pt
\shipout\box\chart
\end{document}""")
    Path(name+'.tex').write_text('\n'.join(lines)+'\n')
def xy(x,y):return f'({x:.4f},{y:.4f})'
def text(x,y,s,opt=''):
    add(r'\node[inner sep=0pt,'+opt+'] at '+xy(x,y)+' {'+s+'};')
def line(a,b,opt):add(r'\draw['+opt+'] '+a+' -- '+b+';')
def frame(panel,title,xlabel,xlo,xhi,ylo,yhi,xt,yt):
    left=41+239*panel
    def point(x,y):return xy(left+188*(x-xlo)/(xhi-xlo),36+132*(y-ylo)/(yhi-ylo))
    text(left,188,r'\textbf{('+('b' if panel else 'a')+')}\\quad '+title,'anchor=west'.replace(' ',''))
    text(left+94,7,xlabel)
    for x,label in xt:
        text(left+188*(x-xlo)/(xhi-xlo),24,'$'+label+'$','font=\\footnotesize')
        line(point(x,ylo),point(x,yhi),'slate!17,line width=.35pt')
    for y,label in yt:
        text(left-5,36+132*(y-ylo)/(yhi-ylo),'$'+label+'$','anchor=east,font=\\footnotesize')
        line(point(xlo,y),point(xhi,y),'slate!17,line width=.35pt')
    line(point(xlo,ylo),point(xhi,ylo),'slate,line width=.6pt')
    line(point(xlo,ylo),point(xlo,yhi),'slate,line width=.6pt')
    return point
def ticks(xs):return [(x,str(x)) for x in xs]
def curve(f,pts,style):
    add(r'\draw['+style+'] '+' -- '.join(f(x,y) for x,y in pts)+';')
def dot(f,x,y,c='red',r=1.6):
    add(r'\filldraw[fill='+c+',draw=white,line width=.45pt] '+f(x,y)+f' circle ({r}pt);')
def label(f,x,y,s,c='navy'):
    add(r'\node[font=\footnotesize,inner sep=1.3pt,fill=white,text='+c+'] at '+f(x,y)+' {'+s+'};')
nv='navy,line width=1.1pt'
rd='red,line width=1.1pt'
begin()
arr=[(j,float(kernel(j,0,Q(1),h)),float(kernel(j,0,Q(1),h/16))) for j in range(0,121,2)]
assert [j for j,v,n in arr if v<n]==list(range(32,121,2))
f=frame(0,r'Individual actions $K$','Even spin $J$',0,120,-6.6,-2,ticks(range(0,121,30)),[(j,'10^{'+str(j)+'}') for j in range(-6,-1)])
curve(f,[(j,math.log10(v)) for j,v,n in arr],nv)
curve(f,[(j,math.log10(n)) for j,v,n in arr],rd+',dashed')
label(f,32,-3.15,r'Wide $h$')
label(f,85,-4.23,r'Narrow $h/16$','red')
f=frame(1,r'Signed difference $10^5(K_h-K_{h/16})$','Even spin $J$',24,120,-2.1,4.2,ticks([24,48,72,96,120]),ticks([-2,0,2,4]))
line(f(24,0),f(120,0),'slate,line width=.65pt')
pts=[(j,1e5*(v-n)) for j,v,n in arr if j>=24]
assert max(y for _,y in pts)<4.2
curve(f,pts,'slate!70,line width=.7pt')
for j,y in pts:dot(f,j,y,'red' if y<0 else 'navy',2.8 if j==64 else 1.5)
line(f(64,-1.62),f(74,1.1),'red,line width=.6pt')
label(f,76,1.45,r'$J=64$','red')
end('cutoff')
begin()
f=frame(0,'Imposed budget',r'Cubic moment $X$',0,1600,0,1600,ticks([0,400,800,1200,1600]),ticks([0,400,800,1200,1600]))
U=t['k16_X']
curve(f,[(0,0),(U,U),(0,t['k16_B']),(0,0)],nv+',fill=navy!6')
label(f,390,1180,r'Quartic $B$')
label(f,1180,720,r'$B=X$')
dot(f,band['X'],band['B'],r=3)
label(f,385,692,'Band','red')
f=frame(1,'Capped forward moments',r'Cubic moment $X$',0,3000,0,5600,ticks([0,1000,2000,3000]),ticks([0,1000,2000,3000,4000,5000]))
low=[(28.8*i,t[f'cap{i}_lo']) for i in range(101)]
high=[(28.8*i,t[f'cap{i}_hi']) for i in range(101)]
curve(f,low+high[::-1]+[low[0]],nv+',fill=navy!6')
line(f(0,0),f(0,800),'red,line width=2pt')
label(f,860,3970,r'Quartic $B$')
label(f,1990,1100,r'Lower edge')
dot(f,band['X'],band['B'],r=3)
label(f,530,1550,'Band','red')
end('regions')
begin()
f=frame(0,'Occupied fractions of the caps',r'Squared mass $y$',.8,2.2,0,1,ticks([1,1.5,2]),ticks([0,.25,.5,.75,1]))
for key,style in [('rho0',nv),('rho4',rd+',dashed')]:
    v=band[key]
    curve(f,[(.8,0),(1,0),(1,v),(2,v),(2,0),(2.2,0)],style)
label(f,1.50,.65,r'Equal scalar $v/2$')
label(f,1.50,.24,r'Opposite four $u/9$','red')
f=frame(1,'Accumulated crossing residual',r'Upper limit $y$',.8,2.2,-1250,50,ticks([1,1.5,2]),ticks([-1200,-900,-600,-300,0]))
u=9*band['rho4']
def residual(y):return -4*1600*u*(1-max(1,min(2,y))**(-6))/6
curve(f,[(i/100,residual(i/100)) for i in range(80,221)],rd)
line(f(.8,0),f(2.2,0),'navy,dashed,line width=.7pt')
label(f,1.7,-229,'Required value')
label(f,1.75,-840,'Band','red')
dot(f,2,residual(2),r=2.6)
end('continuum')
