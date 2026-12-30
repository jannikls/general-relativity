"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,csv,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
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
def curve(xys,color='navy',w=1.5):
    body.append(r'\draw['+color+f',line width={w}bp] '+' -- '.join(pt(*pair) for pair in xys)+';')
base=D/'code' if (D/'code').exists() else D
rows=(base/'proof/fields').read_text().splitlines()
def profile(t):
    for j in range(28):
        x,h=[int(z)/512 for z in rows[3*j].split()]
        u=(t-x)/h
        if -1e-10<=u<=.80000001:
            def at(k):
                v=0
                for c in reversed(rows[3*j+k].split()):v=v*u+float(c)
                return v
            a,n=at(1),at(2)
            return math.sqrt(t/3)*a,(-.5-1.5*a+2*t*n/3)/(1-a)
    raise ValueError(t)
start('profile',191)
X=lambda t:34+130*t
Y=lambda a:35+100*(a+.2)
for t in [0,.5,1,1.5,2,2.5,3]:
    line(X(t),28,X(t),173,'slate' if t in (1,3) else 'grid',.55,',dashed' if t in (1,3) else '')
    label(X(t),17,'$%s$'%t)
for j in range(-1,6):
    v=j/5
    line(X(0),Y(v),X(3),Y(v),'slate' if not j else 'grid')
    label(27,Y(v),'$%g$'%v,a='east')
ts=[3*(i/480)**2 for i in range(481)]
vals=[profile(t) for t in ts]
for j,col in enumerate(('rust','navy')):
    curve([(X(t),Y(z[j])) for t,z in zip(ts,vals)],col)
    for t in (1,3):dot(X(t),Y(profile(t)[j]),col,j)
dot(X(.616739285),Y(0),'rust',1,2.6)
label(X(.616739285)+6,45,'Reversal','rust','west')
label(168,182,'Sound','navy')
label(425,182,'Light','navy','east')
label(228,143,r'$\beta=l/d$','navy')
label(325,110,r'$xa$','rust')
label(444,17,'$t$','navy')
finish()
start('regions',185)
X=lambda s:39+45*s
Y=lambda y:92+9*y
def rect(x,y,u,v,col,style):
    body.append(r'\draw['+col+',line width=1.1bp,'+style+'] '+pt(x,y)+' rectangle '+pt(u,v)+';')
rect(X(-.001),Y(-6),X(5),Y(6),'navy','fill=shade')
rect(X(-.001),Y(-7.8),X(1.05),Y(7.8),'rust','densely dashed')
for v in [-7.8,-6,0,6,7.8]:
    line(34,Y(v),270,Y(v),'slate' if v==0 else 'grid',.45,',dotted' if v else '')
    label(27,Y(v),'$%g$'%v,a='east')
for v in [0,1.05,5]:
    label(X(v),9,'$%g$'%v)
for v,col,j in [(.5,'rust',1),(2.8105525,'navy',0)]:dot(X(v),92,col,j,3.0)
label(X(.5),106,'Shift','rust')
label(X(2.81),106,r'$\lambda_1$','navy')
label(40,178,r'$\operatorname{Im}s$','navy')
label(285,9,r'$\operatorname{Re}s$','navy')
line(292,152,311,152,'navy',1.25)
label(319,152,r'Broad rectangle','navy','west')
label(319,137,'Two simple zeros',a='west')
line(292,113,311,113,'rust',1.25,',densely dashed')
label(319,113,'Tall rectangle','rust','west')
label(319,98,'Shift only',a='west')
label(292,68,r'Energy for $\operatorname{Re}s>1$','navy','west')
label(292,48,r'Comparison for $|\operatorname{Im}s|\ge 7.8$','navy','west')
label(292,26,'Left edges drawn at zero',a='west')
finish()
start('transfer',146)
vals=[]
for l in (base/'evidence/independent.txt').read_text().splitlines():
    if l.startswith('disk '):vals.append(float(l.split('[')[1].split()[0])*1e78)
assert len(vals)==56
X=lambda k:34+15.2*k
Y=lambda v:25+32*v
for v in range(4):
    line(27,Y(v),452,Y(v))
    label(21,Y(v),'$%d$'%v,a='east')
for k in range(28):
    y=Y(max(vals[k],vals[k+28]))
    c='navy' if k<12 else 'rust' if k<17 else 'slate'
    line(X(k),25,X(k),y,c,1)
    dot(X(k),y,c,1 if k>=24 else 0)
    if k%2==0 or k==27:label(X(k),13,'$%d$'%k)
for k in (11.5,16.5,23.5):line(X(k),23,X(k),129,'grid',.7,',dashed')
for x,s,c in [(5.5,'Central shot','navy'),(14,'Inward','rust'),(20,'Outward','slate'),(25.5,'Enlarged','slate')]:label(X(x),137,s,c)
finish()
store('labels.json',(json.dumps(labels,indent=1)+'\n').encode())
