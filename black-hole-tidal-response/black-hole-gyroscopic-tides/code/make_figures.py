"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
data=(D/'code' if (D/'code').exists() else D)/'results'
fig=D/'figures';fig.mkdir(exist_ok=True)
pre=r'''\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{navy}{HTML}{14305C}
\definecolor{rust}{HTML}{8C2D19}
\definecolor{slate}{HTML}{4A5568}
\definecolor{grid}{HTML}{D6DCE5}
\definecolor{shade}{HTML}{EDF2F8}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\pagestyle{empty}
\setbox0=\hbox{\begin{tikzpicture}[x=1bp,y=1bp,line cap=round,line join=round,every node/.style={inner sep=0pt,outer sep=0pt,slate,font=\fontsize{9.5}{11}\selectfont}]
'''
end=r'''\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\hoffset=-1in\voffset=-1in
\shipout\box0
\end{document}
'''
def pt(x,y):return f'({x:.4f},{y:.4f})'
def line(x,y,u,v,c='grid',w=.5,style=''):
    body.append(r'\draw['+c+f',line width={w}bp'+style+'] '+pt(x,y)+' -- '+pt(u,v)+';')
def label(x,y,t,col='slate',a='center',origin='axes and notation'):
    body.append(r'\node[anchor='+a+',text='+col+'] at '+pt(x,y)+' {'+t+'};')
    labels.append([name,t,origin])
def dot(x,y,c='navy',style=0,r=2.1):
    if style in (0,1):shape=pt(x,y)+f' circle ({r}bp)'
    elif style in (2,3):shape=pt(x-r,y-r)+' rectangle '+pt(x+r,y+r)
    else:shape=' -- '.join(pt(i,j) for i,j in [(x,y+r*1.35),(x+r*1.15,y-r),(x-r*1.15,y-r)])+' -- cycle'
    body.append(r'\draw[draw='+c+',fill='+('white' if style in (1,3,4) else c)+',line width=.95bp] '+shape+';')
def start(k,h):
    global name,body
    name=k;body=[r'\path (0,0) rectangle (458,'+str(h)+');']
def store(filename,b):
    if '--check' in sys.argv:assert (fig/filename).read_bytes()==b,filename
    else:(fig/filename).write_bytes(b)
def finish():
    tex=pre+'\n'.join(body)+'\n'+end
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp);(d/'figure.tex').write_text(tex)
        r=subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','figure.tex'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if r.returncode or any(w in r.stdout.lower() for w in [b'warning',b'overfull',b'underfull',b'missing character']):raise ValueError(r.stdout[-2000:])
        store(name+'.pdf',(d/'figure.pdf').read_bytes())
    print('PASS TikZ',name)
labels=[]
import re
def path(points,c='navy',w=1.35,style=''):
    body.append(r'\draw['+c+f',line width={w}bp'+style+'] '+' -- '.join(pt(*pair) for pair in points)+';')
def fill(points,c='shade'):
    body.append(r'\fill[fill='+c+'] '+' -- '.join(pt(*pair) for pair in points)+' -- cycle;')

def rect(x,y,u,v,col):
    fill([(x,y),(u,y),(u,v),(x,v)],col)

def records(file,prefix):
    return [s.split() for s in (data/(file+'.txt')).read_text().splitlines() if s.startswith(prefix+' ')]
def heading(x,y,t):
    label(x,y,r'\textbf{'+t+'}','navy','west')
def arrow(pts,c,w=1.5):path(pts,c,w,',-latex')
def curve(fn,a,b,n=75):return [fn(a+(b-a)*j/n) for j in range(n+1)]
from math import sin,cos,pi,log10
modes=records('flow','static')
spectrum={}
for r in modes:
    k=r[1][0]+''.join(x[1] for x in r[1:4])
    assert spectrum.setdefault(k,Q(r[5]))==Q(r[5])
assert len(spectrum)==15
start('sphere',247)
heading(1,239,'A  Horizon flow')
heading(201,239,'B  Signed multipole coefficients')
line(186,11,186,242)
# Orthographic illustration of an oblate quadrupolar cut.
def surf(t,f):
    r=65*(1-.12*(3*sin(t)**2-1))
    return (89+r*cos(t)*sin(f),146+r*(sin(t)*cos(.31)-cos(t)*cos(f)*sin(.31)))
outline=curve(lambda t:(89+72.8*cos(t),146+52*sin(t)),0,2*pi,180)
fill(outline)
body.append(r'\begin{scope}\clip '+ ' -- '.join(pt(*p) for p in outline)+' -- cycle;')
for j in range(-5,6):
    path(curve(lambda t:surf(t,j*pi/10),-pi/2,pi/2),'navy!35',.46)
for j in range(-4,5):
    path(curve(lambda f:surf(j*pi/10,f),-2.0,2.0),'navy!35',.46)
for j in [-1,0,1]:
    arrow(curve(lambda f:surf(.26+j*.5,f),-.96,.0),'navy')
    arrow(curve(lambda t:surf(t,.55),j*.45-.06,j*.45+.36),'rust')
body.append(r'\end{scope}')
path(outline,'navy',1)
label(90,214,r'$\gamma=4\mathcal A q,\quad \mathcal F K w\ \perp\ w$','navy')
line(11,80,26,80,'rust',1.45,',-latex')
label(31,80,r'$\mathrm d U$','rust','west')
line(102,80,117,80,'navy',1.45,',-latex')
label(122,80,r'$X\psi$','navy','west')
label(89,59,r'$\tau=\frac{2 p_1 p_2 p_3}{3D}(L_1+L_2\mp L_3)$','navy',origin='signed law')
line(7,46,171,46)
label(89,30,'117/117 stationary components','navy',origin='flow.txt')
label(89,13,'107/107 angular channels','navy',origin='angular.txt')
X=lambda v:452+16.1*(v+2)
for t in range(-14,-1,2):
    line(X(t),23,X(t),219)
    label(X(t),12,r'$10^{'+str(t)+'}$')
for j,(k,v) in enumerate(spectrum.items()):
    y=213-13.15*j
    label(246,y,k,'slate','east','flow.txt')
    x=X(log10(abs(float(v))))
    c='rust' if v<0 else 'navy'
    line(X(-14.35),y,x,y,c+'!65',.82)
    dot(x,y,c,3 if v<0 else 0,2.55)
label(455,239,r'$|\tau|$','navy','east')
finish()

start('charge',192)
heading(1,184,'A  Pole and charge')
heading(278,184,'B  Two rotation projections')
line(264,4,264,188)
X=lambda q:35+(float(q)+10)*13.2
Y=lambda f:130+4.15*float(f)
for t in [-24,-18,-12,-6,0,6]:
    line(32,Y(t),255,Y(t),'slate' if not t else 'grid',.52)
    label(25,Y(t),'$'+str(t)+'$',a='east')
for t in [-10,-6,-2,2,6]:
    line(X(t),25,X(t),155,'grid',.4)
    label(X(t),14,'$'+str(t)+'$')
label(261,14,r'$q$','navy','east')
label(1,165,r'$F_{12}$','navy','west')
probes=records('angular','probe')
q0=Q(512,105)
line(X(q0),25,X(q0),155,'slate',.7,',dashed')
for j,(p,c,style,xx) in enumerate([(Q(0),'slate',1,55),(Q(1),'navy',2,107),(Q(48,5),'rust',0,157)]):
    f=lambda q:Q(4096,1575)+(q-q0)*(Q(8,45)+p/6)
    line(xx,166,xx+14,166,c,1.15)
    dot(xx+7,166,c,style,2.0)
    label(xx+19,166,'$p='+str(p)+'$',c,'west','angular.txt')
    line(X(-10),Y(f(-10)),X(Q(13,2)),Y(f(Q(13,2))),c,1.22)
    for r in probes:
        if Q(r[2])==p:
            assert f(Q(r[1]))==Q(r[3])
            dot(X(Q(r[1])),Y(Q(r[3])),c,style,2.4)
label(68,42,r'$-4096/175$','rust','west','metric.txt')
label(174,68,r'Slope $16/9$','rust','west','angular.txt')
line(170,71,X(0),Y(f(0)),'rust',.7)
label(277,165,r'Mixed $E_{22}, B_{3,-2}$','navy','west')
label(277,145,r'$q_0=512/105,\quad q=-1024/105$','slate','west','angular.txt')
label(277,124,r'$\delta J_a(q)=-(32/105)M^7 E^{bc}B_{abc}$','rust','west','Komar shift for q=-1024/105')
line(277,109,455,109)
label(277,95,r'Conjugate $E_{22}, E_{2,-2}$','navy','west')
label(277,76,r'$\mathcal R=-(256/45)(\nu_1-\nu_2)$','rust','west','controls.txt')
label(277,56,r'$\ell=1$ source, $\ell=3$ test','slate','west')
line(277,40,455,40)
label(277,25,r'9 dipole-free rows','navy','west','flow.txt')
label(277,10,r'5 independently fixed channels','navy','west','flow.txt')
finish()

start('rates',190)
heading(1,182,'A  Unspun Schwarzschild')
heading(296,182,'B  Balanced rate plane')
line(281,2,281,187)
dy=records('dynamic','vacuum18')
for j in range(2):
    label(68+j*135,161,['$(1,3,-4)$','$(3,-2,-1)$'][j],'navy' if j==0 else 'rust',origin='dynamic.txt')
    for k in range(3):
        label(27+j*135+41*k,143,['$F_{23}$','$F_{31}$','$F_{12}$'][k],origin='dynamic.txt')
for i in range(6):
    y=126-i*18
    label(1,y,str(i+1),'slate','west','multipliers table')
    for j in range(2):
        r=dy[i+j*6]; f,=[t for t in modes if t[1:4]==r[1:4]]
        for k in range(3):
            x=27+j*135+41*k
            u=Q(r[k+7])/(-48*Q(f[4])*Q(f[5]))
            assert u==Q(r[k+4])
            c=['navy','rust'][j]
            line(x,y-7,x,y+7,'grid',.6)
            line(x+4*int(u),y-6,x+4*int(u),y+6,c+'!45',.9)
            line(x,y,x+4*int(u),y,c,1.1)
            dot(x+4*int(u),y,c,0 if not j else 3,2.0)
line(134,11,134,165)
label(3,14,r'$F_{jk}/(-48\tau T)$','navy','west')
label(265,14,r'36/36 exact','rust','east','dynamic.txt')
cx=372;cy=98
line(cx-71,cy,cx+71,cy,'grid',.72)
line(cx,cy-47,cx,cy+63,'grid',.72)
path(curve(lambda t:(cx+46*cos(t),cy+46*sin(t)),0,2*pi,100),'navy!30',.65,',dashed')
arrow([(cx,cy),(cx+56,cy+28)],'navy',1.75)
arrow([(cx,cy),(cx-23,cy+46)],'rust',1.75)
path([(cx+8,cy+4),(cx+4,cy+12),(cx-4,cy+8)],'slate',.75)
label(cx+61,cy+29,r'$\nu$','navy','west')
label(cx-27,cy+50,r'$R$','rust','east')
label(cx,36,r'$\nu\cdot R=0$','navy')
label(cx,14,r'$\mathrm d\mathcal B\ne 0\quad(\tau T\ne 0)$','rust')
finish()
store('labels.json',(json.dumps(labels,indent=1)+'\n').encode())

