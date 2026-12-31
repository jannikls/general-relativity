"""Generate three Palatino figures from the mass law, eigenvectors and measured trajectories."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
pre=r'''\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,draw=slate,text=navy,line cap=round,line join=round,every node/.style={inner sep=1.2pt}]
'''
post=r'''\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\pdfhorigin=0pt\pdfvorigin=0pt
\shipout\box0
\end{document}
'''
def save(name):
    Path(name+'.tex').write_text(pre+'\n'.join(ink)+'\n'+post)
    ink.clear()
ink=[]
def node(x,y,s,a='center',color='navy'):
    ink.append(r'\node[anchor=%s,text=%s] at (%.3f,%.3f) {%s};'%(a,color,x,y,s))
def line(p,style):
    ink.append(r'\draw[%s] '%style+' -- '.join('(%.3f,%.3f)'%tuple(z) for z in p)+';')
def dot(x,y,c,sz=2):
    ink.append(r'\fill[%s] (%.3f,%.3f) circle (%.2fpt);'%(c,x,y,sz))
def axes(x,y,w,h,xb,yb,xt,yt,title,xlab,grid=True):
    X=lambda v:x+w*(v-xb[0])/(xb[1]-xb[0])
    Y=lambda v:y+h*(v-yb[0])/(yb[1]-yb[0])
    node(x,y+h+14,title,'west')
    node(x+w/2,y-26,xlab)
    for v in yt:
        b=Y(v)
        if grid:line([(x,b),(x+w,b)],'slate!22,line width=.38pt')
        node(x-5,b,'$%g$'%v,'east','slate')
    for v in xt:
        a=X(v)
        line([(a,y),(a,y-3)],'slate,line width=.55pt')
        node(a,y-10,'$%g$'%v,color='slate')
    line([(x,y+h),(x,y),(x+w,y)],'slate,line width=.65pt')
    return X,Y
def curve(X,Y,xx,yy,style):
    line(zip(X(xx),Y(yy)),style+',line width=1.1pt')
def key(x,y,style,word):
    line([(x,y),(x+18,y)],style+',line width=1.1pt')
    node(x+22,y,word,'west')
K=1331/1536
def w(r):
    u=K*(r-1)**2/r**3
    return u/(1-2*u)
def det(r):
    u=K*(r-1)**2/r**3
    d=2*K*(r-1)/r**3
    delta=d/u-6*u
    return delta+2*d,delta-d*w(r)/2
def rate(r):
    a,b=det(r);p=4+a+b
    z=-2*a*b/(p+np.sqrt(p*p-4*a*b))
    al=np.sqrt(1-32*K/125)*np.exp(-quad(lambda t:w(t)/t,r,5)[0])
    return 1000*al*np.sqrt(max(0,w(r)*z))/r
rc=3.9522299456691016
l,r=3.6327320884244308,4.53878548888248
X,Y=axes(30,34,182,124,(3.3,4.9),(-.2,.35),[3.4,3.8,4.2,4.6],[-.2,-.1,0,.1,.2,.3],r'\textbf{(a)}\quad Shifted detunings',r'Areal radius $r$')
x=np.linspace(3.3,4.9,160)
a,b=det(x)
for t in (l,r):line([(X(t),34),(X(t),158)],'slate!68,densely dotted')
line([(30,Y(0)),(212,Y(0))],'slate,line width=.6pt')
curve(X,Y,x,a,'navy')
curve(X,Y,x,b,'rust,dashed')
node(X(3.9),Y(.2),r'$\delta+2d$')
node(X(3.91),Y(-.136),r'$\delta-dw/2$',color='rust')
for t,c in [(l,'rust'),(r,'navy')]:dot(X(t),Y(0),c)
X,Y=axes(251,34,185,124,(3.3,4.9),(0,4),[3.4,3.8,4.2,4.6],[0,1,2,3,4],r'\textbf{(b)}\quad Local growth $10^3\Lambda_+$',r'Areal radius $r$')
for t in (l,r):line([(X(t),34),(X(t),158)],'slate!68,densely dotted')
x=(l+r)/2-(r-l)/2*np.cos(np.linspace(0,np.pi,201))
curve(X,Y,x,np.array([rate(t) for t in x]),'navy')
line([(X(rc),34),(X(rc),Y(rate(rc)))],'rust,dashed')
dot(X(rc),Y(rate(rc)),'rust',2.3)
node(X(rc)+18,Y(rate(rc))+1,r'$\Lambda_c$','west','rust')
dot(X(11/3),Y(rate(11/3)),'navy',2.4)
node(X(11/3)-5,Y(rate(11/3)),r'$11/3$','east')
save('branch')
p=np.loadtxt('../orbits/profiles.csv',delimiter=',')
for i,row in enumerate(np.loadtxt('../evidence/profiles.txt')):
    y=188-38*i
    node(0,y,r'$\lambda_{%d}$'%int(row[0]),'west')
    node(76,y,'$%.6f$'%row[1],'east')
    line([(91,y),(433,y)],'slate!45,line width=.5pt')
    X=lambda r:91+(r-2.6)*342/2.5
    for v in [3,3.5,4,4.5,5]:
        if i==0:
            line([(X(v),19),(X(v),207)],'slate!22,densely dotted')
            node(X(v),9,'$%g$'%v,color='slate')
    curve(X,lambda z:y+16*z,p[::3,0],p[::3,i+1],'rust' if i==0 else 'navy')
node(0,221,r'\textbf{Growth rate}','west')
node(91,221,r'\textbf{Normalized axial curl}\quad $\mathscr Z(r)/\mathscr Z(r_{\rm peak})$'.replace('mathscr','mathcal'),'west')
node(260,-5,r'Areal radius $r$')
save('modes')
X,Y=axes(27,34,194,130,(1.6,8),(-4,20),[2,4,6,8],[-4,0,4,8,12,16,20],r'\textbf{(a)}\quad Log curl gain',r'Time $t/10^3$')
def data(tag):
    return np.loadtxt('../orbits/evidence/packet/'+tag+'.csv')[200:]
for name,style in [('warm48','navy'),('free48','rust')]:
    a=data(name)
    curve(X,Y,a[:,0]/1000,np.log(a[:,1]/a[0,1]),style)
node(X(4.1),Y(14),'Coupled')
node(X(6.7),Y(2.4),'Feedback off',color='rust')
X,Y=axes(265,34,170,130,(0,2.7),(2.79,2.90),[0,1,2],[2.8,2.83,2.86,2.89],r'\textbf{(b)}\quad Fitted slope $\times 10^3$',r'$10^3/N^2$')
xx=[]; yy=[]
for n in [64,48,32,20]:
    a=data('warm%d'%n)
    xx.append(1000/n**2);yy.append(1000*np.polyfit(a[:,0],np.log(a[:,1]),1)[0])
line([(265,Y(2.89216731)),(435,Y(2.89216731))],'rust,dashed,line width=.95pt')
node(430,Y(2.883),r'$\lambda_1$','east','rust')
curve(X,Y,np.array(xx),np.array(yy),'navy')
for x,y,n in zip(xx,yy,[64,48,32,20]):
    dot(X(x),Y(y),'navy',2.2)
    node(X(x)+4,Y(y)+6,str(n),'west' if n!=20 else 'south east')
save('signals')
