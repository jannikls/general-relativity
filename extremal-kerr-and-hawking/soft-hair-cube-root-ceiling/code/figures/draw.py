"""Generate three Palatino vector plots from interval midpoints and a smooth quadrature."""
from pathlib import Path
import math,re,subprocess
import numpy as np
root=Path(__file__).resolve().parents[1]
head=r'''\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\pagestyle{empty}
\begin{document}
\pdfhorigin=0pt\pdfvorigin=0pt
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,draw=slate,text=navy,line width=.85pt,line join=round,line cap=round,every node/.style={inner sep=1pt}]
\path[use as bounding box] (0,0) rectangle (440,166);
'''
foot=r'''\end{tikzpicture}}
\pdfpagewidth=\wd0
\pdfpageheight=\dimexpr\ht0+\dp0\relax
\shipout\box0
\end{document}
'''
def reset():
    global code
    code=[]
def finish(name):
    Path(name+'.tex').write_text(head+'\n'.join(code)+'\n'+foot)
    subprocess.run(['pdflatex','-halt-on-error','-interaction=batchmode',name+'.tex'],check=True)
def path(pts,style='navy'):
    code.append(r'\draw['+style+'] '+' -- '.join('(%0.3f,%0.3f)'%p for p in pts)+';')
def label(x,y,t,style=''):
    code.append(r'\node['+style+'] at (%g,%g) {%s};'%(x,y,t))
def dot(x,y,c='red',r=2):
    code.append(r'\fill['+c+'] (%g,%g) circle (%gpt);'%(x,y,r))
def graph(b,xe,ye,xt,yt,title,xlab):
    x,y,w,h=b
    def X(t):return x+w*(t-xe[0])/(xe[1]-xe[0])
    def Y(t):return y+h*(t-ye[0])/(ye[1]-ye[0])
    for u in yt:
        path([(x,Y(u)),(x+w,Y(u))],'slate!23,line width=.5pt')
        label(x-4,Y(u),'$%g$'%u,'anchor=east,font=\\small,text=slate')
    for u in xt:
        path([(X(u),y),(X(u),y-2)])
        label(X(u),y-10,'$%g$'%u,'font=\\small,text=slate')
    path([(x,y+h),(x,y),(x+w,y)])
    label(x+w/2,y-25,xlab)
    label(x-1,156,r'\textbf{'+title+'}','anchor=west')
    return X,Y
def curve(seq,X,Y,f,style):
    path([(X(u),Y(f(u))) for u in seq],style+',line width=1.15pt')
reset()
lines=[tuple(map(float,re.findall(r'\[([0-9.]+)',x))) for x in (root/'evidence/quadrature.log').read_text().splitlines()[1:26]]
def K(t):return max(a-b*t for a,b in lines)
def cost(x):return -math.log(x)-(1/x-1)*math.log1p(-x) if x<1 else 0
X,Y=graph((24,34,176,107),(0,1),(0,4.2),[0,.25,.5,.75,1],[0,1,2,3,4],'(a)   Savings at fixed spread',r'Mean count $x$')
xx=np.linspace(.05,1,151)
curve(xx,X,Y,cost,'red')
curve([0,1],X,Y,lambda x:K(1)*x,'slate,dashed')
curve(xx,X,Y,lambda x:K(1)*x+cost(x),'navy')
label(124,128,'sum','font=\\small')
label(146,72,'count','text=red,font=\\small')
label(106,49,'prediction','text=slate,font=\\small')
dot(X(.355),Y(cost(.355)+K(1)*.355))
X,Y=graph((252,34,177,107),(0,3),(3.06,3.14),[0,1,2,3],[3.06,3.08,3.10,3.12,3.14],'(b)   Sparse lower envelope',r'Normalized spread $t$')
xgrid=np.linspace(.15,1,8001)
cg=np.array([cost(x) for x in xgrid])
curve(np.linspace(0,3,241),X,Y,lambda t:min(cg+K(t)*xgrid)+.204*(t-1),'navy')
path([(X(0),Y(3.068)),(X(3),Y(3.068))],'red,dashed')
label(424,54,r'$3.068$','text=red,anchor=east,font=\\small')
dot(X(1),Y(cost(.355)+K(1)*.355))
finish('saving')
reset()
label(12,156,r'\textbf{(a)   Interpolation sites}','anchor=west')
code.append(r'\draw[slate] (94,85) circle (63pt);')
for y in range(-6,7):
    for x in range(-6,7):
        if x*x+y*y>=49:continue
        u,v=94+9*x,85+9*y
        if (x+y)%2:dot(u,v,'navy',1.65)
        elif y>0 or (y==0 and x>0):
            code.append(r'\draw[slate] (%g,%g) circle (1.7pt);'%(u,v))
dot(94,85,'red',3.3)
for u,t,c in [(8,'center','red'),(60,'coarser','navy'),(118,'same layer','slate')]:
    if c=='slate':code.append(r'\draw[slate] (118,8) circle (1.9pt);')
    else:dot(u,8,c,2.1)
    label(u+6,8,t,'font=\\small,anchor=west,text='+c)
X,Y=graph((226,34,202,107),(-.6,10.6),(0,.36),range(11),[0,.1,.2,.3],'(b)   Increment in nats per area',r'Layer $j$')
vals=[float(x) for x in re.findall(r'layer \d+ 32 .*?gain \[([0-9.e+-]+)',(root/'evidence/hermitian.log').read_text())]
assert len(vals)==11
for i,y in enumerate(vals):
    code.append(r'\fill[navy] (%g,34) rectangle (%g,%g);'%(X(i)-5,X(i)+5,Y(y)))
    dot(X(i),Y(y),'red',1.6)
finish('lattice')
reset()
X,Y=graph((28,34,172,107),(0,1),(1.2,1.52),[0,.25,.5,.75,1],[1.2,1.3,1.4,1.5],'(a)   Excess over the logarithm',r'Centered pulse fraction $\tau/T$')
a,w=np.polynomial.legendre.leggauss(112)
def excess(t):
    if t==1:return math.pi**2/8
    u=np.arcsin(t*a)
    return 1.5+.5*np.sum(w[:,None]*w[None,:]*np.log(np.cos((u[:,None]+u[None,:])/2)))
path([(X(0),Y(1.5)),(X(1),Y(1.5))],'red,dashed')
curve(np.linspace(0,1,160),X,Y,excess,'navy')
dot(X(1),Y(math.pi**2/8))
label(159,47,r'$\pi^2/8$','text=red')
label(237,156,r'\textbf{(b)   Two compensations}','anchor=west')
def pulse(oy,shift,desc):
    xx=lambda t:292+66*t
    for s in [-.5,.5]:
        path([(xx(s),oy-18),(xx(s),oy+31)],'slate!60,dashed')
    path([(242,oy),(432,oy)],'slate')
    path([(xx(-.035),oy),(xx(-.035),oy+29),(xx(.035),oy+29),(xx(.035),oy)],'navy,line width=1.15pt')
    t=np.linspace(0,1,36)
    path([(xx(shift+(.12 if shift<1 else .23)*(s-.5)),oy-17.65*math.sin(math.pi*s)**2) for s in t],'red,line width=1.15pt')
    label(431,oy+17,desc,'anchor=east,text=red,font=\\small')
pulse(110,1.43,'exterior')
pulse(47,.3125,'interior')
label(259,16,r'$-T/2$')
label(325,16,r'$T/2$')
label(422,16,r'$u$')
finish('news')
