"""Produce the three figure PDFs in the requested output directory with pdfLaTeX."""
import math,sys,subprocess as sp,tempfile
from pathlib import Path
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=True)
data=[r.split() for r in Path(__file__).resolve().parents[1].joinpath("independent/independent512.log").read_text().splitlines()]
def render(name,height=162):
    pre=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\pagestyle{empty}
\begin{document}
\pdfpagewidth=450pt\pdfpageheight=HEIGHTpt\pdfhorigin=0pt\pdfvorigin=0pt
\shipout\hbox{\begin{tikzpicture}[x=1pt,y=1pt,line join=round,line cap=round,
every node/.style={inner sep=0pt,font=\small},line width=.85pt,slate]
\path[use as bounding box] (0,0) rectangle (450,HEIGHT);
\begin{pgfinterruptboundingbox}
""".replace("HEIGHT",str(height))
    end=r"""\end{pgfinterruptboundingbox}
\end{tikzpicture}}
\end{document}"""
    with tempfile.TemporaryDirectory(dir=out) as d:
        path=Path(d,name+'.tex')
        path.write_text(pre+'\n'.join(lines)+'\n'+end)
        p=sp.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',path.name],cwd=d,stdout=sp.PIPE)
        log=path.with_suffix('.log').read_text()
        assert p.returncode==0 and not any(w in log for w in ['Warning','Overfull','Underfull']),p.stdout.decode()[-1500:]
        (out/(name+'.pdf')).write_bytes(path.with_suffix('.pdf').read_bytes())
    lines.clear()
lines=[]
def pos(x,y):return f'({x:.4f},{y:.4f})'
def label(x,y,t,col='slate',anchor='center'):
    lines.append(r'\node['+col+',anchor='+anchor+'] at '+pos(x,y)+' {'+t+'};')
def draw(pts,col='slate'):
    lines.append(r'\draw['+col+'] '+'--'.join(pos(*p) for p in pts)+';')
def dot(x,y,c='navy',r=1.6):
    lines.append(r'\fill['+c+'] '+pos(x,y)+f' circle ({r}pt);')
def axes(x,y,xticks,yticks,title,unit):
    a,b=x(xticks[0]),x(xticks[-1])
    for n in yticks:
        draw([(a,y(n)),(b,y(n))],'slate!18')
        label(a-6,y(n),'$'+str(n)+'$','slate','east')
    draw([(a,133),(a,28),(b,28)])
    for n in xticks:
        draw([(x(n),25),(x(n),28)])
        label(x(n),18,'$'+str(n)+'$')
    label((a+b)/2,6,unit)
    label(a,151,title,'navy','west')
for panel,tag in enumerate(['G','doubling']):
    x=lambda n:28+panel*225+(math.log2(n)-1)*185/(5-panel)
    y=lambda v:30+v*(10 if panel else 125)
    axes(x,y,[2,4,8,16,32]+([] if panel else [64]),[0,2,4,6,8,10] if panel else [0,0.2,0.4,0.6,0.8],
        r'\textbf{(b)}\quad $L^2\log(G_{2L}/G_L)$' if panel else r'\textbf{(a)}\quad $G_L$','Side $L$')
    points=[(x(int(r[1])),y(float(r[2]))) for r in data if r[0]==tag and r[1]!='inf']
    v=1/65 if panel else float(next(r[2] for r in data if r[:2]==['G','inf']))
    draw([(x(2),y(v)),(x(32 if panel else 64),y(v))],'rust,dash pattern=on 4pt off 2pt')
    draw(points,'navy,line width=1.05pt')
    for a,b in points:dot(a,b,'navy',1.45)
    label(x(28 if panel else 55),y(v)+(10 if panel else -12),r'$1/65$' if panel else r'$G_\infty$','rust','east')
render('spectrum')
for i,g in enumerate(['1','0']):
    x=lambda n:27+225*i+n*7.45
    y=lambda v:28+v*116
    axes(x,y,[0,4,8,12,16,20,24],[0,0.2,0.4,0.6,0.8],
         [r'\textbf{(a)}\quad $\mathrm{SU}(2)$',r'\textbf{(b)}\quad $\mathrm{U}(1)$ at equal initial $u$'][i],
         r'Depth $k$')
    label(x(24),151,'$c_1$','navy','east')
    v=0.2002245631455311
    draw([(x(0),y(v)),(x(24),y(v))],'slate,dash pattern=on 3pt off 2pt')
    for j,z in enumerate(['23','30','40','60']):
        u=float(next(r[4] for r in data if r[:4]==['grid','S',z,'0']))
        pts=[(x(0),y(u))]+[(x(int(r[3])),y(float(r[4]))) for r in data if r[:3]==['step',g,z]]
        c=['navy','rust','navy','rust'][j]
        draw(pts,c+',line width=1.05pt')
        for a,b in pts:dot(a,b,c,1.35)
        if i:label(x(24)+4,b,['2.3','3','4','6'][j],c,'west')
        else:
            a,b=pts[[5,7,10,16][j]]
            label(a+5,b+(3 if j else -4),['2.3','3','4','6'][j],c,'west')
            a,b=pts[[6,9,13,21][j]]
            dot(a,b,c,2.7);dot(a,b,'white',1.25)
render('flows')
label(10,151,r'\textbf{(a)}\quad Pinned cube','navy','west')
label(238,151,r'\textbf{(b)}\quad Sufficient curvature region','navy','west')
def cube(i):
    return 40+91*(i&1)+42*(i>>2),28+73*((i>>1)&1)+29*(i>>2)
for i in range(8):
    for j in (1,2,4):
        if not i&j:draw([cube(i),cube(i+j)],'rust' if i==0 else 'navy')
for i in range(8):
    a,b=cube(i)
    dot(a,b,'rust' if not i else 'navy',3.3)
    if i:dot(a,b,'white',1.8)
label(40,14,'Pinned root','rust')
label(174,14,'Free spins','navy')
x=lambda a:261+a*1350
y=lambda b:28+b*410
r=math.sqrt((3-math.sqrt(7))/6)
lines.append(r'\fill[navy!8] '+pos(x(0),y(0))+'--'+pos(x(r/2),y(0))+'--'+pos(x(0),y(r))+'--cycle;')
draw([(x(0),136),(x(0),28),(435,28)])
for a in [0,0.04,0.08,0.12]:
    draw([(x(a),25),(x(a),28)])
    label(x(a),17,'$'+str(a)+'$')
for a in [0,0.1,0.2]:
    draw([(x(0)-3,y(a)),(x(0),y(a))])
    label(x(0)-7,y(a),'$'+str(a)+'$','slate','east')
draw([(x(0),y(r)),(x(r/2),y(0))],'navy,line width=1.15pt')
draw([(x(0),y(.1)),(x(.04),y(.1)),(x(.04),28)],'rust,dashed')
dot(x(.04),y(.1),'rust',2.7)
label(245,132,r'$\delta$','navy')
label(344,6,r'Boundary chord $\varepsilon$')
label(390,115,r'$2\varepsilon+\delta=\sqrt{\gamma/6}$','navy')
render('cells')

