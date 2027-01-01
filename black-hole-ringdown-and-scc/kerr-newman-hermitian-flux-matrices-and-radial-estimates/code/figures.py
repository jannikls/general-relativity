"""Write three vector figure sources. Run from the archive root and use pdfLaTeX."""
from math import sqrt,log10
from pathlib import Path
out=[]
def emit(s): out.append(s)
def pt(x,y): return f'({x:.4f},{y:.4f})'
def line(points,style='ink',suffix=''):
    emit(r'\draw['+style+']'+'--'.join(pt(*p) for p in points)+suffix+';')
def label(x,y,t,anch='center',color='ink',size='8.5'):
    emit(r'\node[inner sep=0pt,text='+color+',anchor='+anch+r'] at '+pt(x,y)+r'{\fontsize{'+size+r'}{10}\selectfont '+t+'};')
def dot(x,y,c='ink',r=1.95):
    emit(r'\filldraw[fill='+c+',draw=white,line width=0.45pt]'+pt(x,y)+f' circle ({r}pt);')
def title(x,y,t): label(x,y,r'\textbf{'+t+'}','west','ink','10')
def finish(name,height):
    s=r"""\documentclass{article}
\usepackage[paperwidth=520pt,paperheight=HEIGHTpt,margin=0pt]{geometry}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{ink}{RGB}{20,48,92}
\definecolor{wine}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\tikzset{gridline/.style={slate!23,line width=.35pt},axis/.style={slate,line width=.58pt}}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\pagestyle{empty}
\begin{document}
\noindent\begin{tikzpicture}[x=1pt,y=1pt,line join=round,line width=1pt]
\path[use as bounding box] (0,0) rectangle (519,HH);
\begin{pgfinterruptboundingbox}
""".replace('HEIGHT',str(height)).replace('HH',str(height-1))
    Path(name+'.tex').write_text(s+'\n'.join(out)+r"""
\end{pgfinterruptboundingbox}
\end{tikzpicture}
\end{document}
""")
    out.clear()
def axes(left,bottom,w,h,xt,yt):
    for x,t in xt:
        line([(x,bottom),(x,bottom+h)],'gridline')
        label(x,bottom-5,'$'+str(t)+'$','north','slate','8')
    for y,t in yt:
        line([(left,y),(left+w,y)],'gridline')
        label(left-5,y,'$'+str(t)+'$','east','slate','8')
    line([(left,bottom+h),(left,bottom),(left+w,bottom)],'axis')

title(9,201,'(a)  Radial symbol')
title(177,201,'(b)  Background cap')
title(346,201,'(c)  Compact forcing')
label(89,181,r'$R=1-\kappa U_*(1-g^2)$')
label(256,181,r'$a^2+Q^2\leq 0.99$')
label(431,181,r'$\ell=2,\quad \omega=1,\quad a=0$')
X=lambda v:91+64*v
Y=lambda v:55+36*v
curve=[(X(t),Y(1/(1-t*t))) for t in (sqrt(2/3)*i/80 for i in range(-80,81))]
line(curve,'draw=none,fill=wine!10','--cycle')
axes(27,55,128,108,[(X(i),i) for i in [-1,0,1]],[(Y(i),i) for i in range(4)])
line(curve,'wine,line width=1.1pt')
dot(X(0),Y(1),'wine',2.45)
label(90,132,'forbidden','center','wine')
label(90,71,'allowed')
label(27,172,r'$\kappa U_*$','west')
label(161,39,'$g$','west')
line([(192,55),(318.72,55),(192,161.92)],'draw=none,fill=ink!9','--cycle')
axes(192,55,128,108,[(192+128*i,i) for i in [0,0.5,1]],[(55+108*i,i) for i in [0,0.5,1]])
line([(192,163),(320,55)],'slate,densely dashed,line width=.6pt')
line([(192,161.92),(318.72,55)],'ink,line width=.95pt')
line([(192,55),(318.72,55)],'wine,line width=1.2pt')
label(192,172,'$Q^2$','west')
label(325,39,'$a^2$','west')
label(203,95,r'$42\,196$','west')
label(203,82,'leaves','west')
label(290,139,'extremal','center','slate')
line([(282,131),(269,99)],'slate,line width=.5pt')
X=lambda v:376+v*126/16
Y=lambda v:55+v*108/6
axes(376,55,126,108,[(X(v),v+12) for v in [0,4,8,12,16]],[(Y(v),'10^{'+str(v+1)+'}') for v in [0,2,4,6]])
data=[float(t.split()[6]) for t in Path('checks/forcing.log').read_text().splitlines() if t.startswith('ell 2 ')]
assert len(data)==5
line([(X(i*4),Y(log10(data[0])+4*i*log10(2)-1)) for i in range(5)],'wine,line width=1pt')
for i,v in enumerate(data): dot(X(i*4),Y(log10(v)-1),'ink',2.65)
label(376,172,'norm ratio','west')
label(396,144,'$1/Q$','west','wine')
label(438,31,r'$-\log_2 Q$')
label(91,25,'double root at the minimum','center','slate','8')
label(256,25,r'$Q=0$ excluded from ILED','center','wine','8')
line([(9,17),(509,17)],'gridline')
label(259,7,r'High-level sign test at $r=3$ \quad $C/|\lambda|=9/10$ \quad $\kappa=100$ \quad $\mathcal W/|\lambda|^2>1/500$ \quad $1/100-U<0$','center','ink','8.5')
finish('radial',216)

rp=1+sqrt(.03)
for i,f in enumerate((.8,1)):
    l=36+257*i
    title(l-24,247,['(a)  Strict superradiance','(b)  Synchronism'][i])
    label(l+104,229,r'$\omega='+('0.8' if i==0 else '')+r'm\Omega_H$')
    om=1.8*f/(rp**2+.81)
    z=.9*om
    K=4+4*.16*z*(1.68-z)/.84**2
    P=lambda h:(om*((rp+h)**2+.81)-1.8)**2-K*h*(h+2*(rp-1))
    for k in (0,1):
        a,b,h=([(1.8,3,118),(1,1,118)][i] if k==0 else (.08,.2,47))
        ybase=[100,29][k]
        top=[1.6 if i==0 else 1.1,.16][k]
        X=lambda u:l+210*u/a
        Y=lambda v:ybase+h*(v+b)/(top+b)
        grid=([0,.4,.8,1.2,1.6] if i==0 else [0,.25,.5,.75,1]) if k==0 else [0,.02,.04,.06,.08]
        ticks=([-3,-2,-1,0,1] if i==0 else [-1,-.5,0,.5,1]) if k==0 else [-.1,0,.1]
        xs=[a*j/350 for j in range(351)]
        roots=[0] if i==1 else []
        for u,v in zip(xs,xs[1:]):
            if P(u)*P(v)<0:
                for _ in range(44):
                    m=(u+v)*.5
                    if P(m)*P(u)>0: u=m
                    else: v=m
                roots.append((u+v)/2)
        pts=[(X(u),Y(P(u))) for u in xs if -b<=P(u)<=top]
        shade=[(X(u),Y(min(P(u),0))) for u in xs]
        line(shade+[(X(a),Y(0)),(X(0),Y(0))],'draw=none,fill=wine!11','--cycle')
        axes(l,ybase,210,h,[(X(u),u) for u in grid],[(Y(v),v) for v in ticks])
        line([(l,Y(0)),(l+210,Y(0))],'axis')
        line(pts,'ink,line width=1.1pt')
        for u in roots: dot(X(u),Y(0),'wine',2.5)
        if k==0:
            label(l+4,ybase+h-9,r'$\mathcal P$','west')
            label(l+96,Y(-.84 if i==0 else -.27),r'$\mathcal P<0$','center','wine')
            label(l+207,ybase+9,r'$r-r_+$','east')
        else:
            label(l+208,68,'horizon detail','east','slate','8')
            label(l+105,8,r'$r-r_+$')
line([(259,12),(259,248)],'gridline')
finish('barrier',260)

def read(name):
    rows=[]
    for t in Path('general/results/linuxA/validated/'+name+'512.dat').read_text().splitlines()[1:]:
        c=t.split()
        if int(c[2])<0: continue
        vals=[float(v.strip('[]').split('+/-')[0]) for v in c[6:11]]
        rows.append((vals[0],max(vals[1:])))
    assert len(rows)==24
    return rows
data=read('interval')
fixed=read('flux')
title(8,251,'(a)  Absolute excess reflected fraction')
title(8,105,'(b)  Largest relative residual by case')
for b in range(4):
    x=62+b*112
    if b%2==0:
        for bot,ht in [(144,78),(31,60)]:
            line([(x,bot),(x+112,bot),(x+112,bot+ht),(x,bot+ht)],'draw=none,fill=ink!4','--cycle')
    label(x+56,232,['$(0.5,0.5)$','$(0.9,0.4)$','$(0.7,0.7)$','$(0.3,0.8)$'][b])
    if b: line([(x,31),(x,222)],'gridline')
    for j in range(6):
        label(x+(j+.5)*112/6,20,chr(65+j),'center','slate','8')
def lev(y): return 222+y*78/8
def res(y): return 31+(y+132)*60/72
for ticks,Y in [([0,-2,-4,-6,-8],lev),([-120,-100,-80,-60],res)]:
    for t in ticks:
        line([(62,Y(t)),(510,Y(t))],'gridline')
        label(56,Y(t),'$10^{'+str(t)+'}$','east','slate','8')
for i,((g,ri),(f,rf)) in enumerate(zip(data,fixed)):
    x=62+(i+.5)*112/6
    y=lev(log10(abs(g)))
    c='ink' if g>0 else 'wine'
    line([(x,144),(x,y)],c+'!45,line width=.7pt')
    dot(x,y,c,2.4)
    if i==7:
        emit(r'\draw[ink,line width=.6pt]'+pt(x,y)+' circle (4.1pt);')
        label(x-6,y-7,r'$0.31605532\ldots$','east','ink','8')
    for r,col in ((ri,'ink'),(rf,'wine')):
        dot(x,res(log10(r)),col,2.15)
for y,c in [(-70,'ink'),(-119,'wine')]:
    line([(62,res(y)),(510,res(y))],c+'!70,thin,densely dashed')
for x,y,t,c in [(310,251,'amplified','ink'),(415,251,'attenuated','wine'),(310,105,'interval','ink'),(415,105,'fixed','wine')]:
    dot(x,y,c,2.35)
    label(x+6,y,t,'west',c)
label(285,128,'Each group gives the same six settings in order A through F.','center','slate')
label(285,7,r'Upper bounds at 512 bits \qquad interval $2.452\times10^{-70}$ \qquad fixed $1.354\times10^{-119}$')
finish('gain',263)
