"""Generate three Palatino vector plots from the released tables with pdfLaTeX.
Plotting only. Use a fresh directory as argument to keep auxiliary files there."""
import csv, subprocess, sys
from pathlib import Path
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
def table(name):
    with open(Path(__file__).parent/(name+'.csv')) as f:
        return [[float(x.strip('[]').split()[0]) for x in r] for r in list(csv.reader(f))[1:]]
pan=table('panels')
sample=table('excitation')
band=table('bandnodes')[:61]
cmd=[]
def add(x):cmd.append(x)
def xy(x,y):return f'({x:.3f},{y:.3f})'
def line(points,style='slate'):
    add('\\draw['+style+'] '+'--'.join(xy(*p) for p in points)+';')
def dot(point,col='navy',r=1.65):
    add('\\fill['+col+'] '+xy(*point)+f' circle ({r}pt);')
def label(x,y,t,col='slate',anchor='center',extra=''):
    add(r'\node[anchor='+anchor+',text='+col+',inner sep=1.7pt,'+extra+'] at '+xy(x,y)+' {'+t+'};')
def finish(name,H):
    s=r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=458pt,paperheight=HEIGHTpt,margin=0pt]{geometry}
\pagestyle{empty}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{brick}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfhorigin=0pt\pdfvorigin=0pt
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,font=\small,line cap=round,line join=round]
\path[use as bounding box] (0,0) rectangle (458,HEIGHT);
\begin{pgfinterruptboundingbox}
BODY
\end{pgfinterruptboundingbox}
\end{tikzpicture}}
\shipout\box0
\end{document}
""".replace('HEIGHT',str(H)).replace('BODY','\n'.join(cmd))
    (out/(name+'.tex')).write_text(s)
    subprocess.run(['pdflatex','-interaction=batchmode','-halt-on-error',name+'.tex'],cwd=out,check=True)
    cmd.clear()
def axes(l,b,w,h,x0,x1,y0,y1,xt,yt,xlabel,ylabel,yn=1,xn=1,showx=True):
    def X(x):return l+w*(x-x0)/(x1-x0)
    def Y(y):return b+h*(y-y0)/(y1-y0)
    for x in xt:
        line([(X(x),b),(X(x),b+h)],'slate!18,line width=.35pt')
        if showx:label(X(x),b-3,f'${x:.{xn}f}$',anchor='north')
    for y in yt:
        line([(l,Y(y)),(l+w,Y(y))],'slate!23,line width=.35pt')
        label(l-2,Y(y),f'${y:.{yn}f}$',anchor='east')
    line([(l,b+h),(l,b),(l+w,b)],'slate,line width=.65pt')
    if xlabel:label(l+w/2,b-23,xlabel)
    if ylabel:label(l-31-(yn-1)*4,b+h/2,ylabel,extra='rotate=90')
    return lambda x,y:(X(x),Y(y))
def path(pts,col,width=1.1):line(pts,col+f',line width={width}pt')
def legend(x,y,col,s):
    line([(x,y),(x+15,y)],col+',line width=1.2pt')
    label(x+17,y,s,col,'west','fill=white')
def head(x,y,t):label(x,y,r'\textbf{'+t+'}','navy','west',r'font=\normalsize')
head(39,228,'(a)  Continued frequencies')
head(274,228,'(b)  Equal-spin pairs')
f=axes(40,34,170,174,0,1,-1.80,0,[0,.25,.5,.75,1],[0,-.4,-.8,-1.2,-1.6],r'$\mathrm{Re}\,\omega$',r'$\mathrm{Im}\,\omega$',1,2)
add(r'\fill[slate!10] '+xy(*f(.48,-.88))+' rectangle '+xy(*f(.68,-.68))+';')
for n in [0,1,2,3,4,7,5,6]:
    col={5:'brick',6:'navy'}.get(n,'slate')
    pts=[f(*row[2+2*n:4+2*n]) for row in pan]
    path(pts,col,1.15 if n in [5,6] else .83)
    dot(pts[0],col)
    x,y=pts[0]
    label(x-3,y,'$'+str(n)+'$',col,'east')
g=axes(278,34,170,174,.48,.68,-.88,-.68,[.50,.55,.60,.65],[-.85,-.8,-.75,-.70],r'$\mathrm{Re}\,\omega$',r'$\mathrm{Im}\,\omega$',2,2)
for k,fmt in [(870000,'0.870'),(897000,'0.897'),(915000,'0.915')]:
    r=next(t for t in sample if t[0]==k)
    p,q=g(*r[1:3]),g(*r[4:6])
    line([p,q],'slate,dashed,line width=.8pt')
    x,y=(p[0]+q[0])/2,(p[1]+q[1])/2
    label(x,y,'$'+fmt+'$','slate','center','fill=white')
    dot(p,'brick',2.2);dot(q,'navy',2.2)
for j,col in [(1,'brick'),(4,'navy')]:
    path([g(*r[j:j+2]) for r in sample if 865000<=r[0]<=920000],col)
label(286,170,'$n=5$','brick','west')
label(403,96,'$n=6$','navy')
finish('frequencies',242)
head(29,208,'(a)  Factor magnitudes')
head(272,208,'(b)  Opposition in the complex plane')
f=axes(31,35,177,150,.84,.96,0,11,[.84,.87,.90,.93,.96],[0,2,4,6,8,10],'Spin $a$','',0,2)
add(r'\fill[slate!12] '+xy(*f(.895,0))+' rectangle '+xy(*f(.901,11))+';')
for j,col in [(9,'brick'),(12,'navy'),(15,'slate')]:
    pts=[f(r[0]/1e6,r[j]) for r in sample]
    path(pts,col,1)
    for p in pts:dot(p,col,1.13)
legend(38,175,'brick',r'$|B_5|$')
legend(38,161,'navy',r'$|B_6|$')
legend(38,147,'slate',r'$|B_5+B_6|$')
label(116.5,174,'$I$')
g=axes(277,35,170,150,2.5,4.1,5.55,6.85,[2.6,3,3.4,3.8],[5.6,6,6.4,6.8],r'Real part',r'Imaginary part',1,1)
for r in band[::10]:
    line([g(*r[7:9]),g(-r[10],-r[11])],'slate!58,line width=.75pt')
for j,sign,col in [(7,1,'brick'),(10,-1,'navy')]:
    pts=[g(sign*r[j],sign*r[j+1]) for r in band]
    path(pts,col,1.16)
    for p in pts[::10]:dot(p,col,1.75)
label(301,68,'$B_5$','brick')
label(293,163,'$-B_6$','navy')
finish('factors',220)
# Three ordinate scales share a spin axis. Markers use bracket centers.
land=[(.896915,'slate',r'$\min\,g$'),(.897667355,'slate',r'$\mathrm{Re}\,a_*$'),(.898955,'brick',r'$\max\,|B_5|$'),(.899510,'navy',r'$\max\,|B_6|$')]
for idx,(j,col,b,lo,hi,yt,title) in enumerate([
    (16,'slate',221,.06645,.0705,[.067,.068,.069,.070],r'$g$'),
    (9,'brick',128,6.62,7.01,[6.7,6.8,6.9,7.0],r'$|B_5|$'),
    (12,'navy',35,7.10,7.65,[7.2,7.4,7.6],r'$|B_6|$')]):
    f=axes(55,b,382,79,.895,.901,lo,hi,[k/1000 for k in range(895,902)],yt,'Spin $a$' if idx==2 else '','',3 if idx==0 else 1,3,idx==2)
    label(10,b+39,title,col,extra='rotate=90,font=\\normalsize')
    for i,(a,c,s) in enumerate(land):
        line([f(a,lo),f(a,hi)],c+'!72,line width=.75pt,'+('densely dotted' if i==1 else 'dashed'))
        if idx==0:
            x,y=f(a,hi)
            label(x+[-2,2,-7,8][i],y+12,s,c)
    pts=[f(r[0]/1e7,r[j]) for r in band]
    path(pts,col,1.2)
    for p in pts[::5]:dot(p,col,1.55)
    k=0 if idx==0 else idx+1
    a=land[k][0]
    v=[.06667301,6.983095,7.607665][idx]
    dot(f(a,v),col,2.7);dot(f(a,v),'white',1.25)
finish('landmarks',327)
