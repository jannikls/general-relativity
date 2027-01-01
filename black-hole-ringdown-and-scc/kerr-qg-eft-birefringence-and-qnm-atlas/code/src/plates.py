"""Write the four manuscript drawings as self-contained vector TeX files.
Run at the package root with an empty output directory as argument.
"""
from pathlib import Path
from math import sqrt, log10, log, hypot
from fractions import Fraction
from decimal import Decimal as D, getcontext
import sys, json
from scipy.interpolate import CubicSpline
from verify import sealed
sealed(Path('cert'))
out=Path(sys.argv[1])
getcontext().prec=40
def read(n):return json.loads(Path('cert/'+n+'.json').read_text())
summary=read('summary')
def value(z):return D(z.split()[0].lstrip('['))
def rat(s):return float(Fraction(s.strip('()')))
def start():
    global code
    code=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=458pt,paperheight=215pt,margin=0pt]{geometry}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pagestyle{empty}
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,font=\small,text=slate,inner sep=0pt,line join=round]
\path[use as bounding box] (0,0) rectangle (458,215);
\begin{scope}[overlay]"""]
def finish(name):
    code.append(r"""\end{scope}\end{tikzpicture}}
\noindent\box0\par
\end{document}""")
    (out/(name+'.tex')).write_text('\n'.join(code)+'\n')
def pt(x,y):return f'({x:.3f},{y:.3f})'
def label(x,y,t,k='center',color='slate'):
    code.append(r'\node[anchor='+k+',text='+color+'] at '+pt(x,y)+' {'+t+'};')
def line(a,b,c,d,style):
    code.append(r'\draw['+style+'] '+pt(a,b)+' -- '+pt(c,d)+';')
def dot(x,y,c,sz=1.6,hollow=False):
    code.append(r'\draw[draw='+c+',fill='+('white' if hollow else c)+',line width=.8pt] '+pt(x,y)+f' circle ({sz}pt);')
def axes(side,xlim,ylim,xt,yt,title,xlab):
    global X,Y,left
    left=34+side*229
    X=lambda x:left+183*(x-xlim[0])/(xlim[1]-xlim[0])
    Y=lambda y:36+134*(y-ylim[0])/(ylim[1]-ylim[0])
    for a in xt:
        v,t=(a,str(a)) if type(a)!=tuple else a
        line(X(v),36,X(v),32.7,'slate,thin')
        label(X(v),24,'$'+t+'$')
    for a in yt:
        v,t=(a,str(a)) if type(a)!=tuple else a
        line(left, Y(v),left+183,Y(v),'slate!58,thin' if v==0 else 'slate!22,thin')
        label(left-5,Y(v),'$'+t+'$','east')
    line(left,36,left,170,'slate,thin')
    line(left,36,left+183,36,'slate,thin')
    label(left,203,r'\textbf{'+title+'}','west','navy')
    label(left+91.5,8,xlab)
def curve(p,style,points=False):
    code.append(r'\begin{scope}\clip '+pt(left,36)+' rectangle '+pt(left+183,170)+';')
    code.append(r'\draw['+style+',line width=1pt] '+' -- '.join(pt(X(x),Y(y)) for x,y in p)+';')
    if points:
        for x,y in p:dot(X(x),Y(y),style.split(',')[0],1.45,True)
    code.append(r'\end{scope}')
def key(dx,c,t,dash=False):
    line(left+dx,184,left+dx+16,184,c+',line width=1pt'+(',dashed' if dash else ''))
    label(left+dx+20,184,t,'west',c)
def mark(x,y,c):
    line(X(x),36,X(x),170,'slate!65,densely dotted')
    dot(X(x),Y(y),c,2.4,True)
def seq(x,y,n=240):return [x+(y-x)*j/n for j in range(n+1)]
start()
F=lambda r:180*(r-1)*(7*r*r-30*r+31)/(r**5.5*(r+3)**2)
chi=lambda r:sqrt(r)*(3-r)/2
roots=[float(value(v['chi'])) for v in read('arb512')['roots']]
beam=[(rat(v['a']),rat(v['cubic'])) for v in read('beam') if rat(v['a'])>=0]
r=seq(1,3,420)
print('kernel range',min(map(F,r)),max(map(F,r)))
axes(0,(1,3),(-4.6,4.6),[1,1.5,2,2.5,3],[-4,-2,0,2,4],r'(a) Signed ring coefficients',r'Radius $\rho$')
key(0,'navy',r'$F_3$')
key(53,'red',r'$-F_3$',True)
for sign,st in [(1,'navy'),(-1,'red,dashed')]:
    curve([(z,sign*F(z)) for z in r],st)
for v in read('beam'):
    if rat(v['a'])>=0:dot(X(rat(v['s'])**2),Y(rat(v['cubic'])),'navy',1.25,True)
axes(1,(0,.86),(-.2,.25),[0,.2,.4,.6,.8],[-.2,-.1,0,.1,.2],r'(b) Interior sign changes',r'Spin $\chi$')
key(0,'navy',r'$F_3(\rho(\chi))$')
dot(left+99,184,'navy',1.6,True)
label(left+105,184,'saddle','west')
curve([(chi(z),F(z)) for z in r],'navy')
for x,y in beam:
    if x<.86 and -.2<y<.25:dot(X(x),Y(y),'navy',1.45,True)
for x in roots:mark(x,0,'red')
label(X(roots[0])-5,Y(.2),'$0.36154$','east','red')
label(X(roots[1])-5,Y(.2),'$0.83153$','east','red')
finish('ring')
start()
ph=read('arb512')['phases']
axes(0,(22,65),(6,26),[25,35,45,55,65],[6,10,14,18,22,26],r'(a) Two-leg phase in thousands',r'$-\log D$')
key(0,'navy',r'Cubic')
key(80,'red',r'Quartic',True)
for t,st in [('cubic','navy'),('quartic','red,dashed')]:
    for b in (3,5):
        u=[(p['n']*log(10)-log(b*b-6),float(value(p[t]))/1000) for p in ph if p['beta']==b]
        curve(u,st)
        for x,y in u:dot(X(x),Y(y),st.split(',')[0],2.1,b==5)
axes(1,(-.2,2.2),(-8.5,-1),[(0,'12{-}16'),(1,'16{-}24'),(2,'24{-}28')],[(i,'10^{'+str(i)+'}') for i in [-8,-6,-4,-2]],r'(b) Absolute slope residual',r'Exponent pair $(n_1,n_2)$')
dot(left+4,184,'slate',2)
label(left+12,184,r'$\beta=3$','west')
dot(left+85,184,'slate',2,True)
label(left+93,184,r'$\beta=5$','west')
for t,st,m in [('cubic','navy',240),('quartic','red,dashed',192)]:
    for b in (3,5):
        u=[(i+(.046 if b==5 else -.046),log10(abs(value(p[t+'_slope'])-m*D(3).sqrt()))) for i,p in enumerate(p for p in ph if p['beta']==b and p['n']>12)]
        curve(u,st)
        for x,y in u:dot(X(x),Y(y),st.split(',')[0],2,b==5)
finish('phases')
start()
grid=[q for p in read('grid') for q in p['modes'] if q['l']==2]
axes(0,(0,1),(-.405,.335),[0,.2,.4,.6,.8,1],[-.4,-.2,0,.2],r'(a) Cubic half-difference $h$',r'Spin $\chi$')
key(0,'navy',r'$\mathrm{Re}\, h$')
key(80,'red',r'$\mathrm{Im}\, h$',True)
for i,st in enumerate(['navy','red,dashed']):curve([(p['a'],p['half'][0][i]) for p in grid],st,True)
for q in summary['roots'][:2]:mark(q['estimate'],0,'navy')
sp=CubicSpline([p['a'] for p in grid],[[p['plus'][0][0]/p['w'][0],-p['plus'][0][1]/p['w'][1]] for p in grid])
def score(x):
    a,b=sp(x)
    return hypot(a/.02,b/.10)/summary['sensitivity']['median']
axes(1,(.83,.863),(0,.55),[.83,.84,.85,.86],[0,.1,.2,.3,.4,.5],r'(b) Even response $S/S_{\rm med}$',r'Spin $\chi$')
key(0,'navy','spline')
label(left+88,184,r'$\sigma=(0.02,0.10)$','west')
curve([(x,score(x)) for x in seq(.83,.863)],'navy')
for p in grid:
    x=p['a']
    if .83<=x<=.863:dot(X(x),Y(score(x)),'navy',1.3,True)
for q,t in zip(summary['roots'][6:8],[r'$\mathrm{Re}=0$',r'$\mathrm{Im}=0$']):
    x=q['estimate']
    line(X(x),36,X(x),Y(.45),'red,dashed,thin')
    label(X(x),Y(.49),t,'center','red')
x=summary['sensitivity']['min_at']
dot(X(x),Y(score(x)),'red',2.45)
label(X(x)-7,Y(.062),'$0.11042$','east','red')
finish('doublet')
start()
names=[r'C^3',r'C^2{}^\star C',r'A^2',r'B^2',r'AB']
axes(0,(-10.6,8.5),(-.55,4.55),[-10,-5,0,5,8],[(4-j,t) for j,t in enumerate(names)],r'(a) Response at $\chi=0.853$',r'Fractional derivative')
key(0,'navy',r'$\delta f/f$')
key(80,'red',r'$\delta\tau/\tau$',True)
line(X(0),36,X(0),170,'slate!60,thin')
for j,v in enumerate(summary['response']['0.853']):
    for i,c in enumerate(['navy','red']):
        y=Y(4-j)+(3 if i==0 else -3)
        line(X(0),y,X(v[i]),y,c+',line width=1pt'+(',dashed' if i else ''))
        dot(X(v[i]),y,c,1.8,i)
axes(1,(-9,-1),(-.55,4.55),[(i,'10^{'+str(i)+'}') for i in [-9,-7,-5,-3,-1]],[(4-j,t) for j,t in enumerate(names)],r'(b) Repeat spread at $\chi=0.99$',r'Maximum absolute change')
key(0,'navy',r'$m>0$')
key(80,'red',r'all $m$',True)
for j,(a,b) in enumerate(zip(summary['final99_vs_sharp_corotating'],summary['final99_vs_sharp'])):
    y=Y(4-j)
    line(X(log10(a)),y,X(log10(b)),y,'slate!60,thick')
    dot(X(log10(a)),y,'navy',2.1)
    dot(X(log10(b)),y,'red',2.1,True)
finish('diagnostics')
