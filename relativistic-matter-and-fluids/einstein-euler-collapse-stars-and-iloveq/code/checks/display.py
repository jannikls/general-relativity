"""Produce the compact tables and the vector plotting sources from the data."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import csv, re
getcontext().prec=110
base=Path(__file__).resolve().parents[1]
def box(tok):
    a,b,p=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',tok).groups())
    return D(a).scaleb(-p),D(b).scaleb(-p)
def fmt(pair,places):
    a,b=pair
    assert f'{a:.{places}f}'==f'{b:.{places}f}'
    return f'{a:.{places}f}'
def mid(pair):return sum(pair)/2
rows={}
for line in (base/'response/certificates.txt').read_text().splitlines():
    tag,i,k,*rest=line.split()
    rows[tag,int(i),k]=list(map(box,rest))
rad={}
for line in (base/'evidence/extra.log').read_text().splitlines():
    if line.startswith('match ') and 'eig0=' in line:
        _,k,n,*_=line.split()
        rad[k,int(2*D(n))]=D(line.split('eig0=')[1].split()[0])
modes=[list(map(D,r)) for r in list(csv.reader((base/'response/modes.csv').open()))[1:]]
def line(*tokens):
    return ' & '.join('$'+str(v)+'$' for v in tokens)+r'\\'
def save(file,lines):Path(file+'.tex').write_text('\n'.join(lines)+'\n')
out=[]
for k in ('1000','100000'):
    if out:out.append(r'\midrule')
    for i in range(1,6):
        p,_,_,c,l,I,L,Q=rows['match',i,k]
        out.append(line(k,i/2,fmt(p,9),fmt(c,8),fmt(l,8),fmt(I,7),fmt(Q,7),f'{rad[k,i]:+.6f}'))
save('matched',out)
for part in (0,1):
    out=[]
    for i in range(3*part,3*part+3):
        if out:out.append(r'\midrule')
        for k in ('1','3','6','10','16','24','30'):
            c,l,I,L,Q=rows['grid',i,k]
            out.append(line(i/2,f'{D(k)/100:.2f}',fmt(c,8),fmt(l,8),fmt(I,6),fmt(L,4),fmt(Q,6)))
    save('grid'+str(part),out)
out=[]
for n,s,c,r,co,a,b,x,y,_ in modes:
    out.append(line(n,f'{s:.7f}',f'{c:.7f}',f'{co:.7f}',f'{a:.7f}',f'{b:.8f}',f'{x:.7f}',f'{y:.7f}'))
save('frequencies',out)
head=r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage{amsmath}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,font=\small,text=navy,
 line cap=round,line join=round,line width=1pt]
"""
tail=r"""\end{tikzpicture}}
\pdfpagewidth=\wd0
\pdfpageheight=\dimexpr\ht0+\dp0\relax
\hoffset=-1in\voffset=-1in
\shipout\box0
\end{document}"""
def point(x,y):return f'({float(x):.3f},{float(y):.3f})'
def node(x,y,t,opt=''):
    p.append(r'\node['+opt+'] at '+point(x,y)+' {'+t+'};')
def draw(points,opt):
    p.append(r'\draw['+opt+'] '+' -- '.join(point(x,y) for x,y in points)+';')
def marker(x,y,col,shape=0):
    if shape==0:p.append(r'\fill['+col+'] '+point(x,y)+' circle (2.65pt);')
    if shape==1:p.append(r'\draw['+col+',fill=white] '+point(x-2.25,y-2.25)+' rectangle '+point(x+2.25,y+2.25)+';')
    if shape==2:p.append(r'\draw['+col+',fill=white] '+point(x,y+3)+' -- '+point(x-3,y-2)+' -- '+point(x+3,y-2)+' -- cycle;')
def graph(file):save(file,[head]+p+[tail])
p=[]
for x,t in [(0,r'\textbf{a}\quad Sonic direction'),(254,r'\textbf{b}\quad Outgoing directions')]:
    node(x,154,t,'anchor=west')
    draw([(x,141),(x+221,141)],'slate!45,line width=.4pt')
draw([(10,68),(213,68)],'->,slate,line width=.65pt')
draw([(112,7),(112,131)],'->,slate,line width=.65pt')
draw([(22,119),(112,68)],'navy,line width=1.3pt')
draw([(112,68),(202,17)],'rust,line width=1.3pt')
marker(112,68,'slate')
node(111,131,r'$\theta$','anchor=east')
node(216,68,r'$\kappa-\kappa_\ast$','anchor=north east')
node(45,82,'Secondary')
node(165,49,'Primary','text=rust')
node(112,-4,'Signed slope splitting','text=slate')
draw([(260,46),(474,46)],'->,slate,line width=.65pt')
draw([(367,8),(367,132)],'->,slate,line width=.65pt')
node(361,128,r'$1+Q$','anchor=east')
node(477,46,r'$u$','anchor=north east')
for h,col,style,word in [(24,'slate','densely dotted','Above'),(0,'rust','solid','Fold'),(-24,'navy','solid','Below')]:
    draw([(367+i,46+h+59*(i/74)**2) for i in range(-74,75,2)],col+','+style+',line width=1.1pt')
    node(443,105+h,word,'anchor=west,text='+col)
    if h<0:
        for j in [-1,1]:marker(367+j*74*(24/59)**.5,46,col)
    if h==0:marker(367,46,col)
node(367,-4,'Displacement from the minimum','text=slate')
graph('directions')
p=[]
for j,title in enumerate([r'\textbf{a}\quad Inertia deficit (\%)',r'\textbf{b}\quad Quadrupole excess (\%)',r'\textbf{c}\quad Radial $\omega_0^2R^3/M$']):
    x=23+j*166
    node(x-18,169,title,'anchor=west')
    ymax=[10,20,6][j]
    ymin=[0,0,-3][j]
    Y=lambda v:36+118*(float(v)-ymin)/(ymax-ymin)
    X=lambda i:x+6+27.7*(i-1)
    for v in [range(0,11,2),range(0,21,5),range(-2,7,2)][j]:
        draw([(x,Y(v)),(x+123,Y(v))],'slate!28,line width=.4pt' if v else 'slate,line width=.7pt')
        node(x-1,Y(v),'$'+str(v)+'$','anchor=east')
    for i in range(1,6):
        node(X(i),25,'$'+str(i/2).replace('.0','')+'$')
    node(x+61,10,r'Index $n$','text=slate')
    for shape,(k,col) in enumerate([('1000','rust'),('100000','navy')]):
        def value(i):
            if j==2:return rad[k,i]
            ix=-3 if j==0 else -1
            r=mid(rows['match',1,k][ix])
            s=mid(rows['match',i,k][ix])
            return 100*((1-s/r) if j==0 else (s/r-1))
        pts=[(X(i),Y(value(i))) for i in range(1,6)]
        draw(pts,col+(',dashed' if shape else ''))
        for a,b in pts:marker(a,b,col,shape)
for i,(k,col) in enumerate([('1000','rust'),('100000','navy')]):
    x=155+112*i
    draw([(x-11,-9),(x+11,-9)],col+(',dashed' if i else ''))
    marker(x,-9,col,i)
    node(x+14,-9,r'$\Lambda='+k+'$','anchor=west')
graph('matches')
p=[]
for j,title in enumerate([r'\textbf{a}\quad Fluid frequency, $\mathrm{Re}(R\omega_f)$',r'\textbf{b}\quad Spacetime mode, $-\mathrm{Im}(R\omega_w)$']):
    x=32+247*j
    node(x-26,176,title,'anchor=west')
    X=lambda v:x+184*((float(v)-.5)/.16 if not j else (float(v)-1)/2.5)
    Y=lambda v:33+122*((float(v)-.40)/.20 if not j else float(v)/2.8)
    for v in ([.4,.45,.5,.55,.6] if not j else [0,.7,1.4,2.1,2.8]):
        draw([(x,Y(v)),(x+184,Y(v))],'slate!30,line width=.4pt')
        node(x-2,Y(v),'$'+str(v)+'$','anchor=east')
    for v in ([.5,.54,.58,.62,.66] if not j else [1,1.5,2,2.5,3,3.5]):
        node(X(v),23,'$'+str(v)+'$')
    draw([(x,155),(x,33),(x+184,33)],'slate,line width=.6pt')
    node(x+92,7,[r'$R\omega_{\rm Cow}$',r'$\mathrm{Re}(R\omega_w)$'][j])
    if not j:
        draw([(X(.5),Y(.5)),(X(.6),Y(.6))],'slate,densely dotted')
        node(X(.538),Y(.56),'Equality','rotate=28,text=slate')
    for i,col in enumerate(['navy','rust','slate']):
        pts=[(X(r[4]),Y(r[5])) if not j else (X(r[7]),Y(-r[8])) for r in modes if r[0]==D(i+1)/2]
        draw(pts,col)
        for a,b in pts:marker(a,b,col,i)
        if not j:
            marker(136+i*85,-11,col,i)
            node(142+i*85,-11,r'$n='+str((i+1)/2)+'$','anchor=west')
graph('waves')

