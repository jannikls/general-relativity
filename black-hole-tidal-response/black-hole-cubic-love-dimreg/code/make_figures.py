"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
data=(D/'code' if (D/'code').exists() else D)/'data'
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
pred=json.loads((data/'predictions.json').read_text())
start('deficits',139)
x=lambda t:85+39*t
for t in range(10):
    line(x(t),17,x(t),109)
    label(x(t),8,str(t))
label(0,128,r'\textbf{Deficit from the reduced ratio}  $(\times 10^{-3})$','navy','west')
for a,c,legend in [(338,'navy','Tensor'),(402,'rust','Vector')]:
    rect(a,124,a+9,132,c);label(a+14,128,legend,a='west')
for i,(k,v) in enumerate([(k,v) for k,v in pred['table'].items() if k.startswith('E2E2B2B2')]):
    law,sym,ms,t,b,s=map(Q,v); y=97-i*33
    label(67,y,['$(E:E)(B:B)$','$(E:B)^2$',r'$\|[E,B]\|_F^2$'][i],'navy','east')
    a=1000*float(-t/sym);z=1000*float(-b/sym)
    rect(x(0),y-6,x(a),y+6,'navy')
    if z:rect(x(a),y-6,x(a+z),y+6,'rust')
    val=law-ms/sym
    label(x(a+z)+7,y,'$'+str(val)+'$','slate','west','quadrupole ratios in predictions.json')
line(85,17,436,17,'slate')
finish()
start('orders',111)
order=list(map(json.loads,(data/'orderings.jsonl').read_text().splitlines()))
a=order[-1]
label(0,101,r'\textbf{Tensor pole search by test leg}','navy','west')
for i,k in enumerate(['No pole','Pole','Weight matters']):
    u=[221,293,348][i]
    dot(u,101,'rust' if i else 'navy',[1,0,4][i],2.7);label(u+9,101,k,a='west')
for i,k in enumerate(['Reference ID','Original','Reordered']):
    label(0,72-24*i,k,'slate','west')
line(0,61,456,61)
line(0,10,456,10)
for j,row in enumerate(a['empty']+[16]):
    u=88+j*24+(15 if row==16 else 0)
    if row==16:line(u-19,10,u-19,83)
    label(u,73,str(row),'navy',origin='ordering records')
    dot(u,48,'navy',1,3)
    hit=row in a['exposed']
    dot(u,24,'rust' if hit else 'navy',0 if hit else 1,3)
    if any(v['id']==row and v['badWeight'] for v in order[27:-1]):
        dot(u+7,31,'rust',4,2.4)
finish()
start('moments',169)
gaunt=list(map(json.loads,(data/'gaunt.jsonl').read_text().splitlines()))
for i in [0,1]:
    a=27+229*i
    X=lambda w:a+190*w
    Y=lambda v:85+350*v
    f=lambda w:(w*w-1)**2*(w*w*(3*w*w-1)/2 if not i else w*(5*w**3-3*w)/2)
    root=1/math.sqrt(3) if not i else math.sqrt(3/5)
    label(a,160,[r'\textbf{(a)}  $(33),\ J=2$',r'\textbf{(b)}  $(23),\ J=3$'][i],'navy','west')
    rec=gaunt[-1-i]['radial'][i]
    label(a+190,160,'$I='+rec+'$','rust','east','Gaunt radial integrals')
    for start_,end_,color in [(0,root,'navy'),(root,1,'rust')]:
        curve=[(X(w),Y(f(w))) for w in [start_+(end_-start_)*j/140 for j in range(141)]]
        fill(curve+[curve[0]],color+'!13')
        path(curve,color,1.4)
    for t in [-.1,0,.1]:
        line(a-2,Y(t),a+190,Y(t),'slate' if not t else 'grid',.45)
        label(a-5,Y(t),'$'+str(t)+'$',a='east')
    line(a,20,a,138,'slate')
    line(a,20,a+190,20,'slate')
    for t in [0,.5,1]:
        line(X(t),20,X(t),17,'slate')
        label(X(t),9,'$'+str(t)+'$')
    label(a+202,9,'$w$','navy')
finish()
store('labels.json',(json.dumps(labels,indent=1)+'\n').encode())

