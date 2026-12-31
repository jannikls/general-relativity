"""Generate three press figures from the tabulations using plain pdfLaTeX with TikZ."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from math import exp,log1p
import csv, subprocess,tempfile
def rows(name):
    with open('results/'+name+'.csv') as f:return list(csv.reader(f))[1:]
header=r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\definecolor{blue}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{gray}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\pdfhorigin=0pt\pdfvorigin=0pt
\pdfpagewidth=470pt\pdfpageheight=226pt
\shipout\hbox{\begin{tikzpicture}[x=1pt,y=1pt,every node/.style={inner sep=0pt,font=\small,text=gray},line cap=round,line join=round]
\path[use as bounding box] (0,0) rectangle (470,226);
"""
def start():buf.clear();buf.append(header)
buf=[]
def node(x,y,t,a='center',style=''):
    buf.append(r'\node[anchor=%s,%s] at (%.3f,%.3f) {%s};'%(a,style,x,y,t))
def path(p,s='gray,line width=.6pt'):
    buf.append(r'\draw[%s] '%s+'--'.join('(%.4f,%.4f)'%(x,y) for x,y in p)+';')
def line(x,y,u,v,s='gray,line width=.6pt'):path([(x,y),(u,v)],s)
def dot(x,y,c='blue',r=2.3):
    buf.append(r'\fill[%s] (%.4f,%.4f) circle (%.3fpt);'%(c,x,y,r))
def finish(stem):
    src='\n'.join(buf)+r'\end{tikzpicture}}\end{document}'+'\n'
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/stem
        p.with_suffix('.tex').write_text(src)
        subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',stem+'.tex'],cwd=d,check=True)
        Path('figures').mkdir(exist_ok=True)
        Path('figures/'+stem+'.pdf').write_bytes(p.with_suffix('.pdf').read_bytes())
grid='gray!22,line width=.4pt'
dash='gray,dash pattern=on 2pt off 2pt,line width=.8pt'
navy='blue,line width=1.2pt'
ruby='red,line width=1.2pt'
def title(x,t):
    node(x,215,r'\textbf{'+t+'}','west','text=blue,font=\\normalsize')
start()
styles=[navy,ruby+',dash pattern=on 5pt off 2pt','gray,line width=1pt,dash pattern=on 1pt off 2pt','blue!55,line width=1.1pt,dash pattern=on 6pt off 2pt on 1pt off 2pt']
for x,t,s in zip([20,143,247,340],[r'$\Xi_0,\ n=1.91$',r'$c_M/E^2$',r'Constant',r'Cancellation, $K=5$'],styles):
    line(x,11,x+20,11,s);node(x+26,11,t,'west')
A=.019392;T=log1p(1.5);n=1.91;m=.3065
def profiles(z):
    x=log1p(z);q=exp(-n*x);d=m*exp(3*x)+1-m;g=1+A*(1-q)/(2*n)
    return [[A*q/g,A/d,A,A*exp(-5*x)*(1-2*x/T-5*x*(1-x/T))],
            [g-1,(exp(3*x)/d)**(A/(6*(1-m)))-1,exp(A*x/2)-1,exp(A*x*(1-x/T)*exp(-5*x)/2)-1]]
for i,lo,hi,ticks,label in [(0,-.5,2,[-.5,0,.5,1,1.5,2],r'(a) \quad Running \ \ $100\alpha_M$'),(1,0,1,[0,.25,.5,.75,1],r'(b) \quad Distance shift \ \ $100(R-1)$')]:
    x0=32+i*238
    def X(z):return x0+191*z/1.5
    def Y(y):return 53+140*(y-lo)/(hi-lo)
    title(x0-21,label)
    for y in ticks:
        line(x0,Y(y),X(1.5),Y(y),grid if y else dash)
        node(x0-6,Y(y),'$%g$'%y,'east')
    for z in [0,.5,1,1.5]:
        line(X(z),50,X(z),53);node(X(z),42,'$%g$'%z)
    node(X(.75),29,r'Redshift $z$')
    path([(x0,193),(x0,53),(X(1.5),53)])
    for k in [2,3,1,0]:path([(X(j/100),Y(profiles(j/100)[i][k]*100)) for j in range(151)],styles[k])
    dot(X(1.5),Y(profiles(1.5)[i][3]*100),'blue!55',2.2)
finish('histories')
start()
title(7,r'(a) \quad Wide dark sirens \ \ $R(z)$')
title(236,r'(b) \quad Weight below or at the cut (\%)')
Y=lambda y:45+(y-.5)*60
for y in [.5,1,1.5,2,2.5,3]:
    line(27,Y(y),214,Y(y),dash if y==1 else grid)
    node(20,Y(y),'$%g$'%y,'east')
for j,(g,k,l,a,q,b,h) in enumerate(r for r in rows('sirens') if r[0]=='wide' and r[1].startswith('R')):
    x=44+j*38
    l,a,q,b,h=[Y(float(v)) for v in (l,a,q,b,h)]
    line(x,l,x,h,navy);line(x-4,l,x+4,l,navy);line(x-4,h,x+4,h,navy)
    line(x,a,x,b,'blue!60,line width=4pt')
    dot(x,q,'white',3.6);dot(x,q,'red',2.6)
    node(x,34,'$'+k[1:]+'$')
node(120,17,r'Redshift $z$')
X=lambda v:313+131*v
for v in [0,.25,.5,.75,1]:
    line(X(v),45,X(v),195,grid);node(X(v),34,'$%g$'%v)
for j,(g,t) in enumerate([('wide','Wide'),('narrow','Narrow'),('spectral','Spectral'),('prior',r'$\Xi_0,n$ prior'),('cm',r'Dark $c_M$'),('flat',r'$c_M$ prior')]):
    y=185-26*j
    node(304,y,t,'east')
    if g in ('prior','flat'):
        vals=[100*a*(log1p(99)/(9.565*9.9) if g=='prior' else 2/12.95) for a in [.0144,.017,.0192]]
    else: vals=[100*float(r[4]) for r in rows('fractions') if r[0]==g]
    line(313,y,457,y,grid)
    for k,(v,c) in enumerate(zip(vals,['blue','gray','red'])): dot(X(v),y+5-5*k,c,2.6)
for x,t,c in [(245,'Pantheon+','blue'),(329,'DESY5','gray'),(398,'Union3','red')]:
    dot(x,15,c);node(x+7,15,t,'west','text='+c)
finish('sirens')
start()
title(5,r'(a) \quad Signed intervals in units of $B_{90}$')
title(244,r'(b) \quad O4a magnitudes in $10^{-14}\,\mathrm{m}$')
X=lambda v:129+57*v
for v in [-1.5,-1,-.5,0,.5,1,1.5]:
    line(X(v),34,X(v),197,dash if abs(v)==1 else grid if v else 'gray')
    node(X(v),23,'$%g$'%v)
f={a:float(v) for g,a,e,v in rows('folded') if g=='4'}
for j,(g,a,e,l,h,*_) in enumerate(r for r in rows('updated') if r[0]=='4' and r[1]!='mg'):
    y=189-16.5*j
    node(29,y,'$'+a+'$','east')
    x,z=X(float(l)/f[a]),X(float(h)/f[a])
    line(x,y,z,y,navy)
    for u in (x,z):line(u,y-3,u,y+3,navy)
node(129,8,r'$A_\alpha/B_{90}$')
node(18,8,r'$\alpha$')
X=lambda v:291+98*v
for v in [0,.4,.8,1.2,1.6]:
    line(X(v),34,X(v),197,grid)
    node(X(v),23,'$%g$'%v)
for j,(k,v,_) in enumerate(rows('ssb')):
    y=192-10.15*j
    text=k.replace('Re',r'\mathrm{Re}\,').replace('Im',r'\mathrm{Im}\,')
    node(283,y,'$'+text+'$','east','font=\\footnotesize')
    c='red' if k.startswith('Im') else 'blue'
    line(291,y,X(float(v)),y,c+'!65,line width=.9pt')
    dot(X(float(v)),y,c,2.4)
node(369,8,r'Marginal upper limit')
finish('coefficients')
