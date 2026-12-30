"""Rebuild the three vector figures. Floating coordinates are for display only."""
import math,json,sys,tempfile,subprocess,re
from pathlib import Path
src=Path(__file__).resolve().parent
data=[[int(x) for x in l.split()] for l in (src/'cert/trials').read_text().splitlines()]
ev=(src/'evidence/gap.log').read_text().splitlines()
trace=[l.split() for l in ev if l.startswith('row ')]
ax=json.loads((src/'evidence/independent.json').read_text())['studio']['outputs'][0][1]
dest=Path(sys.argv[1]).resolve()
dest.mkdir(parents=True,exist_ok=True)
navy='navy'; red='redink'; gray='slate'
def begin(height):
    global lines
    lines=[r'''\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,amssymb,tikz}
\definecolor{navy}{HTML}{14305C}
\definecolor{redink}{HTML}{8C2D19}
\definecolor{slate}{HTML}{4A5568}
\definecolor{grid}{HTML}{CDD5DC}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\pdfhorigin=0pt\pdfvorigin=0pt
\setbox0=\hbox{\begin{tikzpicture}[x=1bp,y=1bp,inner sep=0pt,outer sep=0pt,line cap=round]
\path[use as bounding box] (0,0) rectangle (456,'''+str(height)+r''');
\begin{scope}[overlay]''']
def finish(name):
    lines.append(r'''\end{scope}
\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\ht0\advance\pdfpageheight by\dp0
\shipout\box0
\end{document}''')
    with tempfile.TemporaryDirectory() as w:
        p=Path(w)/(name+'.tex')
        p.write_text('\n'.join(lines))
        r=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',p.name],cwd=w,stdout=subprocess.PIPE)
        if r.returncode or re.search(rb'Warning|Overfull|Underfull',r.stdout):raise ValueError(r.stdout[-2000:])
        (dest/(name+'.pdf')).write_bytes(p.with_suffix('.pdf').read_bytes())
def at(x,y):return f'({x:.4f},{y:.4f})'
def text(x,y,s,c=navy,anchor='center',size=9):
    lines.append(r'\node[fill=white,inner sep=.65bp,anchor='+anchor+',text='+c+r',font=\fontsize{'+str(size)+'}{11}'+r'\selectfont] at '+at(x,y)+' {'+s+'};')
def line(x,y,x1,y1,c='grid',width=.55,style=''):
    lines.append(r'\draw['+c+',line width='+str(width)+'bp'+style+'] '+at(x,y)+' -- '+at(x1,y1)+';')
def dot(x,y,c=navy,r=1.65,hollow=False):
    lines.append(r'\draw['+c+',line width=.85bp,fill='+('white' if hollow else c)+'] '+at(x,y)+' circle[radius='+str(r)+'bp];')
def title(x,y,t):
    text(x,y,r'\textbf{'+t+'}',navy,'west',10)
def floor():
    begin(243)
    title(3,234,'Singlet lower bound in units of $F$')
    text(452,234,r'$\kappa_N\leq(E_1-E_0)/F$',gray,'east')
    x=lambda n:42+5.33*(n-2)
    y=lambda v:144+(v-1100)*1.6
    for v in [1100,1112,1121,1139]:
        line(38,y(v),452,y(v))
        text(32,y(v),f'{v/1000:.3f}',gray,'east')
    for lo,hi in [(2,2),(3,28),(29,39),(40,60)]:
        k=int(trace[lo-2][2]); cy=y(k)
        if hi>lo:line(x(lo),cy,x(hi),cy,navy,1)
        for n in range(lo,hi+1):dot(x(n),cy,navy,1.18 if n!=2 else 2.3)
        text((x(lo)+x(hi))/2+(8 if lo==2 else 0),cy+10,'$N=2$' if lo==2 else f'{lo}--{hi}')
    line(x(61)-2.66,136,x(61)-2.66,214,gray,.6,',dashed')
    line(x(61),144,451,144,red,1.2,',->,>=stealth')
    dot(x(61),144,red)
    text(405,166,'Sixth moments',red)
    text(405,155,r'$N\geq61$',red)
    text(111,193,r'$N=5$ \quad least trace slack',red)
    text(111,181,r'$491.5$ millionths',red)
    line(65,172,x(5),149,red,.7)
    dot(x(5),144,red,2,True)
    line(3,130,453,130)
    title(3,117,'Two matrices')
    text(451,117,'Normalized gap, enlarged scale',gray,'east')
    pos=lambda v:141+(v-5)*49
    text(3,96,'Disk calculation',navy,'west')
    text(3,78,'Hexagon 2612.05550v1',red,'west')
    for j in range(5,12):
        line(pos(j),72,pos(j),103)
        text(pos(j),63,f'$1.2441{40+j}$',gray,size=8)
    for a,b,yp,c in [(5.5,10.3,96,navy),(9.3304,9.3469,78,red)]:
        line(pos(a),yp,pos(b),yp,c,1.9)
        for e in [a,b]:line(pos(e),yp-3,pos(e),yp+3,c,1)
    text(3,47,r'$1.2441455<\Delta_2<1.2441503$',navy,'west')
    text(451,47,r'Hexagon $[1.2441493304,\,1.2441493469]$',red,'east')
    line(3,35,453,35)
    for xp,name,detail in [(3,'arivero, Theorem 6a',r'$\Delta_2>0.39$'),(131,'Shmalo, Zenodo 25734664',r'$\Delta_N\to2$ at fixed colour'),(296,'Brezov, arXiv:2612.42175v1',r'$E_{\rm odd}(N,g)=E_0(N+2,g)$')]:
        text(xp,24,name,gray,'west',8.4)
        text(xp,10,detail,navy,'west',9)
    finish('floor')
def tests():
    begin(221)
    title(3,212,'Quartic product tests')
    title(222,212,'Sturm brackets')
    text(451,212,'410 counts',gray,'east')
    text(3,195,'Gram quadratics spanned',gray,'west')
    for i,(n,r,m) in enumerate([(2,6,6),(3,21,21),(4,45,55)]):
        y=176-i*17
        text(3,y,f'$N={n}$',navy,'west')
        line(41,y,135,y,'grid',5,',line cap=butt')
        line(41,y,41+94*r/m,y,navy if r==m else red,5,',line cap=butt')
        text(145,y,f'{r} of {m}',gray,'west')
    text(3,122,'Two marked rows excluded only at $N=3$.',gray,'west',8.4)
    line(205,119,205,216)
    text(222,196,r'$j\to j+1$',gray,'west')
    text(350,196,'Effective dimension $M$',gray)
    for j in range(4):
        rows=[l.split() for l in ev[:205] if int(l.split()[2])==j]
        yp=180-15*j
        text(245,yp,'$%d\\to %d$'%(j,j+1),navy)
        for row in rows:
            x=270+2.25*(int(row[1])-3)
            for k,c in enumerate([navy,red]):
                line(x,yp+1-5*k,x,yp+4-5*k,c,1.05)
        text(451,yp,str(len(rows)),gray,'east')
    for m in [3,21,40,60,68]:text(270+2.25*(m-3),122,str(m),gray,size=8)
    line(3,111,453,111)
    title(3,99,'Sixth-moment residual margins')
    text(452,99,r'All finite $N\geq61$',gray,'east')
    xx=lambda i:43+3.26*i
    yy=lambda v:23+(v-.008)*5280
    for val in [.008,.012,.016,.018]:
        line(xx(0),yy(val),xx(100),yy(val),red if val==.008 else 'grid',.7,',dashed' if val==.008 else '')
        text(35,yy(val),'$%.3f$'%val,gray,'east',8.4)
    for j,st in enumerate(['0','1/240','1/120','1/80','1/60']):
        text(xx(j*25),11,'$'+st+'$',gray)
    text(449,10,'$z=1/(N-1)$',gray,'east')
    for kind,c,ds,label in [(0,navy,'','Scalar'),(1,red,',dash pattern=on 4bp off 2bp','Tensor')]:
        co=list(map(float,ax.splitlines()[kind].split('coefficients ')[1].split()))
        def val(i):return sum(u*(i/6000.)**k for k,u in enumerate(co))/512e12
        lines.append(r'\draw['+c+',line width=1.1bp'+ds+'] '+' -- '.join(at(xx(i),yy(val(i))) for i in range(101))+';')
        y=yy(val(100))
        dot(xx(100),y,c,1.4)
        text(381,y+(11 if not kind else 0),label,c,'west')
    finish('tests')
def slack():
    begin(195)
    title(3,186,'Excess above the required even floor')
    text(452,186,'Change of estimate',navy,'east',10)
    line(306,5,306,191)
    X=lambda n:42+(n-2)*4.28
    Y=lambda v:37+46*math.log10(v/.0004)
    for v in [.0005,.001,.005,.01,.05,.1]:
        line(40,Y(v),295,Y(v))
        text(35,Y(v),str(v),gray,'east',8.4)
    for v in [2,5,10,15,21,29,39,50,60]:
        text(X(v),26,str(v),gray,size=8.5)
    for n,row in enumerate(trace,2):
        t=data[204+n]
        vals=list(map(int,row[3:6]))
        v=min(vals)*1e-10-(t[2]+t[4])*.001
        xp,yp=X(n),Y(v)
        if n in [22,29,40]:line(xp-2.14,36,xp-2.14,161,gray,.45,',dotted')
        dot(xp,yp,navy if vals.index(min(vals))==0 else red,1.55,vals.index(min(vals))!=0)
    text(97,49,'$491.5$ millionths',red)
    line(62,48,X(5)+3,Y(.0004915)+1,red,.8)
    dot(11,10,navy,1.55)
    text(18,10,'Radial',gray,'west')
    dot(70,10,red,1.55,True)
    text(77,10,'Remaining angular modes',gray,'west')
    text(295,10,'Matrix count $N$',gray,'east')
    for j,(n,v,h,g) in enumerate([(60,'$>1.08594$','1.070','1.050+.071=1.121'),(61,r'$\geq1.052$','1.049','1.034+.066=1.100')]):
        by=163-83*j
        text(318,by,'$N=60$' if not j else r'$N\geq61$',navy,'west',10)
        text(452,by,'Finite' if not j else 'Analytic',gray,'east')
        for k,(t,a,c) in enumerate([('Available',v,navy),('Required','$'+h+'$',red)]):
            text(318,by-17-13*k,t,gray,'west')
            text(452,by-17-13*k,a,c,'east')
        text(385,by-49,'$'+g+'$',navy,size=9.4)
    line(318,97,453,97)
    finish('slack')
floor()
tests()
slack()
