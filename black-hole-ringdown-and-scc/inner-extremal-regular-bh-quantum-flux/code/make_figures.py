"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,subprocess,tempfile,os,sys,json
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
def curve(points,col,style=''):
    body.append(r'\draw['+col+',line width=1.15bp'+style+'] '+' -- '.join(pt(*q) for q in points)+';')
records=(D/'checks/optics.txt').read_text().splitlines()
def interval(t):
    x,e=t.split('e')
    return [int(a)*10.**int(e) for a in x[1:-1].split(',')]
start('rates',163)
x=lambda u:44+274*u
y=lambda v:31+13.8*v
for v in [0,2,4,6,8]:
    line(44,y(v),318,y(v))
    label(35,y(v),str(v),a='east')
for u in [0,0.25,0.5,0.75,1]:
    line(x(u),31,x(u),145)
    label(x(u),19,str(u))
label(181,5,r'$\log_{10}(1/V)$')
body.append(r'\node[rotate=90] at (9,88) {$\log_{10}[T_{VV}(V)/T_{VV}(1)]$};')
for col,style,fun,t,off in [('navy','',lambda u:6*u,r'Cubic, $p=3$',0),('slate',',dashed',lambda u:4*u,r'Double, $p=2$',1),('rust','',lambda u:2*(10**u-1)/math.log(10),'Exponential',2),('navy',',densely dotted',lambda u:2*u,'Conformal cubic',3)]:
    curve([(x(j/160),y(fun(j/160))) for j in range(161)],col,style)
    line(332,122-off*21,351,122-off*21,col,1.15,style)
    label(359,122-off*21,t,col,'west','analytic rates')
finish()
start('profile',171)
def y(t):return 32+(t-.05)*405
for i,u in enumerate([25,100,200]):
    X=36+144*i
    for v in [.1,.2,.3]:
        line(X,y(v),X+119,y(v))
        if i==0:label(26,y(v),str(v),a='east')
    label(X+59,161,'$u='+str(u/1000)+'$','navy',origin='strip frequencies')
    for j,k in enumerate([8,64,256]):
        row=next(l for l in records if l.startswith(f'STRIP 256 {k} {u} ')).split()
        lo,hi,lim=map(interval,row[5:])
        xx=X+18+j*41
        if j==0:line(X,y(lim[0]),X+119,y(lim[0]),'rust',1,',dashed')
        line(xx,y(lo[0]),xx,y(hi[1]),'navy',1.25)
        for val in (lo[0],hi[1]):line(xx-4,y(val),xx+4,y(val),'navy',1.15)
        label(xx,20,str(k),origin='strip exponents')
    line(X,32,X+119,32,'slate',.55)
label(238,5,r'$\log_{10} b$')
body.append(r'\node[rotate=90] at (6,89) {$(\omega/b)\,|B_t|^2$};')
finish()
start('clock',167)
def val(p,z):
    t=f=1.
    for i in range(1,32):
        t*=-z*z/(4*i*(i+.5/(p-1)))
        f+=t
    return f
x=lambda t:34+249*t/.9
y=lambda t:33+109*t
for t in [0,0.25,0.5,0.75,1]:
    line(34,y(t),283,y(t))
    label(26,y(t),str(t),a='east')
for t in [0,0.2,0.4,0.6,0.8]:
    line(x(t),33,x(t),142)
    label(x(t),21,str(t))
label(158,6,r'$v\sqrt{GC}$')
label(35,156,r'$R/R_0$','navy','west')
label(321,156,r'$p$','navy')
label(405,156,r'$v_*\sqrt{GC}$','navy')
xx=lambda t:345+(t-.70)*535
for t in [.70,.80,.90]:
    line(xx(t),33,xx(t),142)
    label(xx(t),21,f'{t:.2f}')
for p in range(2,7):
    row=next(l for l in records if l.startswith(f'ROOT 256 {p} ')).split()
    j=interval(row[3])[0];v=interval(row[4])[0]
    c=['navy','rust','slate','navy','rust'][p-2]
    st=['','',',dashed',',densely dotted',',densely dashed'][p-2]
    curve([(x(v*k/140),y(val(p,j*k/140))) for k in range(141)],c,st)
    Y=132-(p-2)*22
    label(321,Y,str(p),c,origin='optical orders')
    line(345,Y,xx(v),Y,c,1,st)
    dot(xx(v),Y,c,p-2)
    dot(x(v),33,c,p-2,1.5)
finish()
store('labels.json',(json.dumps(labels,indent=2)+'\n').encode())
