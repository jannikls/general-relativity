"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,csv,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
data=(D/'code' if (D/'code').exists() else D)/'law/results'
fig=D/'figures';fig.mkdir(exist_ok=True)
def load(k):return list(csv.DictReader((data/(k+'.tsv')).open(),delimiter='\t'))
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
\setbox0=\hbox{\begin{tikzpicture}[x=1bp,y=1bp,line cap=round,line join=round,every node/.style={inner sep=0pt,outer sep=0pt,slate,font=\fontsize{9.2}{11}\selectfont}]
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
def axis(X,Y,xs,ys,xt,yt,xlo,xhi,ylo,yhi):
    for x in xs:
        line(X(x),Y(ylo),X(x),Y(yhi))
        label(X(x),Y(ylo)-11,'$'+str(x)+'$')
    for y in ys:
        line(X(xlo),Y(y),X(xhi),Y(y))
        label(X(xlo)-5,Y(y),'$'+str(y)+'$','slate','east')
    line(X(xlo),Y(ylo),X(xhi),Y(ylo),'slate',.65)
    line(X(xlo),Y(ylo),X(xlo),Y(yhi),'slate',.65)
    label((X(xlo)+X(xhi))/2,Y(ylo)-26,xt)
    label(X(xlo)-1,Y(yhi)+15,yt,'navy','west')
ev=data.parents[1]/'independent/evidence'
def mids(t):return [float(x) for x in re.findall(r'\[([-+.0-9e]+) ',t)]
def val(t):return mids(t)[0]
masses=['0.5','1.0','1.4','1.4366','2.0','2.3']
symbols=[('navy',0),('slate',3),('rust',0),('rust',4),('navy',3),('slate',4)]
points={m:{} for m in masses}
for key in 'ab':
 for l in (ev/f'resolved-{key}.log').read_text().splitlines():
  if l.startswith('DIRECT'):
   _,m,n,*_=l.split()
   points[m][int(n)]=mids(l)[:2]
drift={r['mu']:val(r['theory']) for r in load('drift')}
start('scaling',321)
for i,(c,k) in enumerate(symbols):
 x=38+71*i
 dot(x,306,c,k,2.4)
 label(x+8,306,r'$\mu='+masses[i]+'$',c,'west','masses in the radial grid')
for j in range(2):
 X=lambda n:30+232*j+(n-10)*19.1
 Y=lambda y:159+(y+(66 if j==0 else 128))*(113/(56 if j==0 else 108))
 axis(X,Y,range(10,21,2),[-60,-50,-40,-30,-20,-10] if not j else [-120,-100,-80,-60,-40,-20],r'Phase label $n$',(r'\textbf{(a)}\quad $\log_{10} E_n$' if not j else r'\textbf{(b)}\quad $\log_{10}|R_n|$'),10,20,-66 if not j else -128,-10 if not j else -20)
 if j:
  line(X(10),Y(-30),X(20),Y(-30),'rust',.7,',dashed')
  label(X(19.8),Y(-30)+6,r'$10^{-30}$','rust','east','comparison tolerance')
 for i in [3,0,1,2,4,5]:
  m=masses[i];c,k=symbols[i]
  pairs=[(X(n),Y(math.log10(abs(points[m][n][j])))) for n in range(10,21)]
  path(pairs,c,1 if i!=3 else .65,',dashed' if i in (1,5) else '')
  for x,y in pairs:dot(x,y,c,k,3.0 if i==3 else 1.25 if i==2 else 1.65)
X=lambda n:30+42.3*(n-10)
Y=lambda y:31+(y-1)*590
axis(X,Y,range(10,21),[1,1.04,1.08,1.12],r'Phase label $n$',r'\textbf{(c)}\quad Relative displacement divided by $nE_n^2\pi\kappa/\sigma^2$',10,20,1,1.12)
for i,m in enumerate(masses):
 c,k=symbols[i];pairs=[]
 for n in range(10,21):
  e,r=points[m][n];pairs.append((X(n),Y(r/(n*e**2*drift[m]))))
 path(pairs,c,.8,',dashed' if i in (1,5) else '')
 for x,y in pairs:dot(x,y,c,k,1.55)
label(X(19.9),Y(1.09),r'limit $=1$','navy','east','asymptotic theorem')
finish()

start('vacuum',267)
X=lambda r:30+r*177
Y=lambda y:113+6.6*y
axis(X,Y,[0,0.25,0.5,0.75,1],[-16,-12,-8,-4,0],r'Polar coordinate $4r/\pi$',r'\textbf{(a)}\quad $\mathcal B_2$ on NHEK',0,1,-16,3)
points=[]
for i in range(181):
 x=i/180;r=math.pi*x/4;h=math.cos(r)**2*math.cos(2*r)
 points.append((X(x),Y(16*(1-h)*(2*h-1))))
path(points,'rust',1.45)
line(X(0),Y(0),X(1),Y(0),'navy',1.3,',dashed')
label(35,104,r'Four-dimensional result','navy','west')
label(130,47,r'v1, Eq.~(12)','rust','east','printed Bach combination')
dot(207,Y(-16),'rust',0,2.5)
label(29,237,r'\textbf{Equator}\quad $H=1$','navy','west')
label(29,217,r'Both expressions vanish.','slate','west')
label(29,187,r'\textbf{Pole}\quad $H=0$','navy','west')
label(29,167,r'Printed value $-16$, required $0$.','rust','west','exact Kerr limit')
line(229,7,229,260)
X=lambda f:264+182*(f-2.6)
Y=lambda s:39+18.9*s
axis(X,Y,[2.6,2.8,3,3.2,3.4,3.6],[0,2,4,6,8],r'Equatorial scale $f_0$',r'\textbf{(b)}\quad Signed root $S$',2.6,3.6,-1,10)
line(X(2.6),Y(0),X(3.6),Y(0),'slate',.8,',dashed')
vac=[(val(t['f0']),val(t['S'])) for t in load('vacuum')]
join=3.593280737181402939
for i,(f,s) in enumerate(vac):dot(X(f),Y(s),'navy' if s>0 else 'rust',0,1.05)
dot(X(join),Y(48-3*join**2),'navy',1,3)
label(432,218,r'NHEK','navy','east')
label(441,177,r'$h_{0+}$','navy','east')
label(299,29,r'$h_{0-}$','rust','west')
line(280,44,285,121,'slate',.5,',dotted')
fill([(277,122),(360,122),(360,210),(277,210)])
label(319,198,r'Endpoints','navy')
XX=lambda f:290+(f-2.665)*1190
YY=lambda v:162+138*v
line(282,162,355,162,'slate',.6,',dashed')
for i in range(80,84):
 f,s=vac[i];x=XX(f);y=YY(s);c='navy' if s>0 else 'rust'
 dot(x,y,c,0,2.1)
 label(x+5,y+4,str(i),c,'west','vacuum endpoint index')
finish()

start('charged',255)
X=lambda i:29+190*i/160
Y=lambda q:118+145*(q-.25)
axis(X,Y,[0,40,80,120,160],[0.3,0.5,0.7,0.9],r'Continuation segment',r'\textbf{(a)}\quad Charged contraction score',0,160,.25,1)
a=[mids(l)[-1] for l in (data.parent/'evidence/maxwell-studio.log').read_text().splitlines() if l.startswith('ARC ')][:160]
b=[mids(l)[4] for l in (ev/'arc-studio.log').read_text().splitlines() if l.startswith('CH ')][:160]
assert len(a)==len(b)==160
for i in range(160):
 line(X(i),Y(a[i]),X(i+1),Y(a[i]),'navy',1.1)
 line(X(i),Y(b[i]),X(i+1),Y(b[i]),'rust',1.1)
line(29,Y(1),219,Y(1),'slate',.8,',dashed')
label(214,216,r'contraction below $1$','slate','east')
label(36,182,r'Primary','navy','west')
label(36,166,r'Independent','rust','west')
X=lambda s:258+184*s
label(257,241-3,r'\textbf{(b)}\quad Two distinct spin questions','navy','west')
for s,y,title,num,c in [(.019519693667,197,r'Charged endpoint',r'$s=0.01951969\ldots$','navy'),(.720912487116,148,r'Separable onset',r'$s=0.72091248\ldots$','rust')]:
 line(X(0),y,X(1),y,'grid',1.5)
 line(X(0),y,X(s),y,c,1.6)
 dot(X(s),y,c,0,2.5)
 label(X(0),y+13,title,c,'west')
 label(X(1),y+13,num,c,'east','charge and separable enclosures')
 for j in [0,.5,1]:label(X(j),y-11,'$'+str(j)+'$')
line(5,85,454,85)
label(28,72,r'\textbf{(c)}\quad Kerr at $\mu=1.4$','navy','west')
label(451,72,r'$53$ alternating signs, at least $52$ static matches','slate','east','solar sign table')
X=lambda j:29+7.86*(j+1)
line(29,42,446,42,'grid')
for r in load('solar'):
 x=X(int(r['j']));v=val(r['residual']);c='navy' if v>0 else 'rust'
 line(x,42,x,42+15*v,c,.8)
 dot(x,42+15*v,c,0,1.55)
label(13,54,'$+$','navy')
label(13,31,'$-$','rust')
for j in [0,10,20,30,40,51]:label(X(j),19,'$'+str(j)+'$')
label(235,5,r'Test index $j$ following the initial point')
line(446,27,446,58,'slate',.7,',dashed')
finish()
store('labels.json',(json.dumps(labels,indent=2,ensure_ascii=False)+'\n').encode())

