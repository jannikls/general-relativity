"""Write three standalone TikZ documents. Run with Python 3, then pdfLaTeX."""
import math as m
from pathlib import Path
from subprocess import run
root=Path(__file__).resolve().parent
def begin():
    global lines
    lines=[r"""\documentclass{article}
\usepackage[paperwidth=500pt,paperheight=254pt,margin=0pt]{geometry}
\usepackage[T1]{fontenc}\usepackage{mathpazo,tikz}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}\pagestyle{empty}\noindent
\begin{tikzpicture}[remember picture,overlay, line width=0.95pt,line join=round,line cap=round,
 every node/.style={inner sep=0pt,font=\small,text=slate}]
\begin{scope}[shift={(current page.south west)},x=1pt,y=1pt]
\fill[white] (0,0) rectangle (500,254);"""]
def end(name):
    lines.append(r'\end{scope}\end{tikzpicture}\end{document}')
    Path(name+'.tex').write_text('\n'.join(lines))
    for _ in range(2):
        run(['pdflatex','-interaction=batchmode','-halt-on-error',name+'.tex'],check=True)
def xy(x,y):return f'({x:.3f},{y:.3f})'
def path(pts,sty='navy',fill=False):
    lines.append(('\\fill' if fill else '\\draw')+'['+sty+']'+'--'.join(xy(*p) for p in pts)+(' --cycle' if fill else '')+';')
def label(x,y,msg,a='center',style='slate'):
    lines.append(r'\node[anchor='+a+',text='+style+'] at '+xy(x,y)+' {'+msg+'};')
def point(x,y,col='navy',style='dot',r=2.65):
    if style=='dot':
        lines.append(r'\filldraw[fill='+col+',draw=white,line width=.65pt]'+xy(x,y)+f' circle ({r}pt);')
    if style=='square':
        path([(x-r,y-r),(x-r,y+r),(x+r,y+r),(x+r,y-r)],col,True)
    if style in ('plus','minus'):
        path([(x-r,y),(x+r,y)],col+',line width=1.45pt')
        if style=='plus':path([(x,y-r),(x,y+r)],col+',line width=1.45pt')
def axes(X,Y,xt,yt,title,xlab,ylab,fmtx=str,fmty=str):
    x,y=X(xt[0]),Y(yt[0])
    for v in yt:
        path([(x,Y(v)),(x+192,Y(v))],'slate!21,line width=.5pt')
        label(x-6,Y(v),'$'+fmty(v)+'$','east')
    for v in xt:
        path([(X(v),y),(X(v),y-3)],'slate,line width=.75pt')
        label(X(v),y-7,'$'+fmtx(v)+'$','north')
    path([(x,y+158),(x,y),(x+192,y)],'slate,line width=.8pt')
    label(x,239,r'\textbf{'+title+'}','west','navy')
    label(x,219,ylab,'west')
    label(x+96,20,xlab)
def scales(a,b,c,d,right=False):
    return lambda v:(294 if right else 43)+192*(v-a)/(b-a), lambda v:48+158*(v-c)/(d-c)
def sample(f,g,n=96):return [(f(i/n),g(i/n)) for i in range(n+1)]
rows={v[0]:list(map(int,v[2:])) for v in (x.split() for x in (root/'independent/data/coeffs').read_text().splitlines())}
def val(q,y):return sum(z*y**j for j,z in enumerate(rows[q]))
def coord(lam):
    y=lam**2/(1-lam**2)
    p,e=val('pole',y),val('equator',y)
    c=m.sqrt(min(1,max(0,-e/(p-e))))
    return 180*m.acos(c)/m.pi,c
low,avg,high=.6746365703881102,.6884853618073003,.7072673132100275
begin()
X,Y=scales(0,90,.67,.71)
xt=list(range(0,91,15));yt=[.67,.68,.69,.70,.71]
curve=[]
for j in range(161):
    lam=low+(high-low)*m.sin(m.pi*j/320)**2
    curve.append((X(coord(lam)[0]),Y(lam)))
path(curve+[(X(90),Y(.71)),(X(0),Y(.71))],'navy!8',True)
path(curve+[(X(90),Y(.67)),(X(0),Y(.67))],'rust!8',True)
axes(X,Y,xt,yt,'(a)  Critical slope',r'Polar angle $\theta$ (degrees)',r'$\lambda=a/\sqrt{1-Q^2}$',fmty=lambda v:f'{v:.2f}')
path([(X(0),Y(avg)),(X(90),Y(avg))],'slate,dashed')
path(curve,'navy,line width=1.25pt')
point(X(coord(avg)[0]),Y(avg))
label(X(22),Y(.701),r'\textit{Focusing}',style='navy')
label(X(67),Y(.678),r'\textit{Defocusing}',style='rust')
label(X(4),Y(avg)+7,'Mean','west')
X,Y=scales(.67,.71,0,1,True)
curve=[(X(.67),Y(1))]
for j in range(161):
    lam=low+(high-low)*m.sin(m.pi*j/320)**2
    curve.append((X(lam),Y(coord(lam)[1])))
curve.append((X(.71),Y(0)))
path(curve+[(X(.67),Y(0))],'rust!8',True)
axes(X,Y,yt,[0,.25,.5,.75,1],'(b)  Defocusing area',r'Slope $\lambda$',r'Belt fraction $c_*$',fmtx=lambda v:f'{v:.2f}')
path(curve,'rust,line width=1.25pt')
for lam,txt in [(avg,r'$1/\sqrt{3}$'),(1/m.sqrt(2),r'$\alpha=1$')]:
    x,y=X(lam),Y(coord(lam)[1])
    path([(x,48),(x,y)],'rust,densely dotted')
    point(x,y,'rust')
    label(x-12,y+4,txt,'east','rust')
end('latitude')
begin()
X,Y=scales(0,1,0,1)
a=[0,.2,.4,.6,.8,1]
axes(X,Y,a,a,'(a)  Scalar sign pairs',r'Charge $Q/M$',r'Spin $a/M$')
path(sample(lambda u:X(m.sin(u*m.pi/2)),lambda u:Y(m.cos(u*m.pi/2))),'slate')
polar=[(0,.86197),(.2,.84425),(.4,.78835),(.6,.68323),(.8,.49330),(.9,.32060),(.95,.1568),(.96,.09095),(.9650205,0)]
path([(X(q),Y(a)) for q,a in polar],'navy,dashed')
for q,a in polar: point(X(q),Y(a),'navy')
for q,a in [(.4,.83285),(.6,.76645),(.8,.57585),(.9,.41345),(.95,.3073),(.96,.27635),(.965,.259225),(.98,.19775),(.992,.12575)]:
    point(X(q),Y(a),'rust','square',1.9)
label(X(.38),Y(.51),r'Polar $+\to-$',style='navy')
path([(X(.38),Y(.56)),(X(.4),Y(.77))],'navy,line width=.7pt')
label(X(.76),Y(.945),r'Equatorial','center','rust')
label(X(.76),Y(.865),r'$-\to+$','center','rust')
path([(X(.73),Y(.81)),(X(.61),Y(.77))],'rust,line width=.7pt')
label(X(.24),Y(.27),'Extremality','west','slate')
path([(X(.05),Y(.27)),(X(.20),Y(.27))],'slate')
X,Y=scales(.94,1,0,.36,True)
axes(X,Y,[.94,.96,.98,1],[0,.09,.18,.27,.36],'(b)  Coupled mean',r'Charge $Q/M$',r'Spin $a/M$')
path(sample(lambda u:X(1-.06*u*u),lambda u:Y(m.sqrt(1-(1-.06*u*u)**2))),'slate')
for line in [l for l in (root/'phase/evidence/finite.txt').read_text().splitlines() if l.startswith('a=')][:10]:
    fields=dict(w.split('=') for w in line.split() if '=' in w)
    a,q,v=map(float,[fields['a'],fields['Q'],fields['C']])
    point(X(q),Y(a),'navy' if v>0 else 'rust','plus' if v>0 else 'minus',2.4)
for yy,sty,col,txt in [(.116,'plus','navy','Positive'),(.058,'minus','rust','Negative')]:
    point(X(.946),Y(yy),col,sty)
    label(X(.95),Y(yy),txt,'west',col)
end('phase')
begin()
for right in (False,True):
    q='.992' if right else '.9878044854'
    X,Y=scales(0,2.8,-2.5 if right else -7,.5 if right else 3,right)
    axes(X,Y,[0,.7,1.4,2.1,2.8],[-2.5,-2,-1.5,-1,-.5,0,.5] if right else [-7,-5,-3,-1,1,3],
         '(b)  Interior charge' if right else '(a)  Third crossing',r'$10^6 h^2$',r'$10^6 D_h\quad (Q=0'+q+')$')
    path([(X(0),Y(0)),(X(2.8),Y(0))],'slate,dashed,line width=.75pt')
    for line in reversed((root/'independent/data/refined.txt').read_text().splitlines()):
        if not line.startswith('Q 0'+q+' '):continue
        row=line.split()
        h,dh,half,ext=[float(row[row.index(s)+1]) for s in ('da','C2','half','ext')]
        x=1e6*h*h
        col='rust' if h>.001 else 'navy'
        path([(X(0),Y(ext*1e6)),(X(x),Y(dh*1e6))],col)
        for u,v in [(x,dh),(x/4,half)]:point(X(u),Y(1e6*v),col)
    label(X(.19),Y(-1.75 if right else -4.5),r'$h=0.0016$','west','rust')
    label(X(.19),Y(-2.22 if right else -5.7),r'$h=0.0009$','west','navy')
end('steps')
