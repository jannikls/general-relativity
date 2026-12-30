"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,csv,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
data=(D/'code' if (D/'code').exists() else D)/'numerics'
fig=D/'figures';fig.mkdir(exist_ok=True)
def load(k):return list(csv.DictReader((data/(k+'.tsv')).open(),delimiter='\t'))
pre=r'''\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{navy}{HTML}{14305C}
\definecolor{teal}{HTML}{087670}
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
def series(k):
    return [dict((a,float(b)) for a,b in row.items()) for row in csv.DictReader((data/(k+'.csv')).open())]
def path(coords,color,width=1.3,style=''):
    body.append(r'\draw['+color+f',line width={width}bp'+style+'] '+' -- '.join(pt(*q) for q in coords)+';')
def frame(left,right,b,t,xs,ys,xt,yt,xlim=None,ylim=None):
    xl,xh=xlim or (xs[0],xs[-1]);yl,yh=ylim or (ys[0],ys[-1])
    X=lambda a:left+(right-left)*(a-xl)/(xh-xl)
    Y=lambda v:b+(t-b)*(v-yl)/(yh-yl)
    for x in xs:
        line(X(x),b-2,X(x),b+1,'slate')
        label(X(x),b-10,'$'+xt(x)+'$')
    for v in ys:
        line(left,Y(v),right,Y(v),'grid',.4)
        label(left-5,Y(v),'$'+yt(v)+'$','slate','east')
    line(left,b,right,b,'slate');line(left,b,left,t,'slate')
    return X,Y
def key(x,y,c,text,style='',marker=None):
    if marker is None:line(x,y,x+16,y,c,1.4,style)
    else:dot(x+8,y,c,marker)
    label(x+21,y,text,c,'west')
def title(x,y,t):label(x,y,t,'navy','west')
def point(x,y,c,r=2):dot(x,y,c,0,r)
start('offset',206)
title(3,197,r'\textbf{(a)}\quad Shooting loci in the $(g_0,g_1)$ plane')
title(258,197,r'\textbf{(b)}\quad Offset refinement at $g_1=-0.0364$')
X,Y=frame(39,225,32,151,[.025,.03,.035,.04,.045,.05],[-.06,-.05,-.04,-.03],lambda x:f'{x:.3f}',lambda x:f'{x:.2f}',(.024,.051),(-.062,-.03))
label(132,5,'$g_0$');label(12,137,'$g_1$')
key(4,178,'slate','DSZ Fig. 3');key(111,178,'navy','Analytic matches',marker=1)
key(4,163,'rust',r'$\epsilon_2=0.003$',',dashed');key(111,163,'teal',r'$\epsilon_2=0.03$',',dash pattern=on 1bp off 2bp')
for rows,c,style in [(series('figure3'),'slate',''),([z for z in series('scan') if z['offset']==.003],'rust',',dashed'),([z for z in series('scan') if z['offset']==.03],'teal',',dash pattern=on 1bp off 2bp')]:
    path([(X(z['height']),Y(z['slope'])) for z in rows],c,1.25,style)
for k in ('map','landmarks','pairs'):
    for row in (data.parent/'records'/(k+'-512.txt')).read_text().splitlines():
        if row.startswith(('row ','pair ')):
            v=row.split();dot(X(float(v[2])),Y(-float('0.0'+v[1])),'navy',1,1.85)
dot(X(.0299),Y(-.0364),'rust',2,2.1)
X,Y=frame(299,446,32,151,[0,1,2,3],[.027,.028,.029,.03],lambda x:['0.03','0.01','0.003','0.001'][x],lambda x:f'{x:.3f}',(-.18,3.18),(.0268,.03065))
label(370,5,r'Offset $\epsilon_2$ (decreasing)')
key(260,178,'rust',r'Zero of frozen $e_2$',marker=2)
key(260,163,'navy',r'Analytic height')
line(299,Y(.02720278449876649),446,Y(.02720278449876649),'navy',1.25)
label(439,Y(.02720278)+10,r'$A=0$','navy','east')
dots=[(X(i),Y(z['height'])) for i,z in enumerate(series('scan')[:4])]
path(dots,'rust',1,',dashed')
for x,y in dots:dot(x,y,'rust',2,2.35)
label(281,150,'$g_0$')
finish()
start('passage',206)
title(3,197,r'\textbf{(a)}\quad Fixed function $\varphi(r)$')
title(252,197,r'\textbf{(b)}\quad Trace zeros near the passage')
key(3,177,'navy','Analytic match');key(111,177,'rust','DOP853 replay',',dashed')
X,Y=frame(29,218,32,157,[0,1,2,3,4,5,6],[0,.5,1,1.5],str,str,None,(-.13,1.82))
label(122,5,r'Curvature $r$')
rows=series('traces')
for v,t in [(18/13,'$a$'),(2.60615256,'$r_c$')]:
    line(X(v),32,X(v),142,'slate',.6,',dotted');label(X(v),150,t)
for k,c,s in [('match','navy',''),('emulation','rust',',dashed')]:
    path([(X(z['r']),Y(z[k])) for z in rows],c,1.45,s)
def ruler(r):return 270+166*(r-2.60)/.07
for v in [2.60,2.62,2.64,2.66]:
    line(ruler(v),32,ruler(v),92)
    label(ruler(v),22,'$'+str(format(v,'.2f'))+'$')
line(270,32,436,32,'slate');label(354,5,r'Curvature $r$')
title(257,177,r'Analytic match')
line(270,143,436,143,'navy',1.25)
x=ruler(2.60615256);dot(x,143,'navy',0,3)
label(x+9,154,'$T=S=0$','navy','west')
label(x+9,132,'$2.60615$','navy','west','joint root')
label(257,109,'Table center with analytic restart','rust','west')
x=ruler(2.640294847);u=ruler(2.66572262)
line(270,77,x,77,'rust',1.25);line(x,77,u,77,'rust',1.25,',dashed')
dot(x,77,'rust',1,3);dot(u,77,'rust',2,2.5)
label(x,90,'$S=0$','rust');label(u,90,'$T=S=0$','rust')
label(x,64,'$2.64029$','rust','center','scalar bracket')
label(u,64,'$2.66572$','rust','center','center collision')
label(351,46,r'Cleared evolution after the first zero')
finish()
start('tail',214)
title(3,206,r'\textbf{(a)}\quad Forward rate $N_q/k$ and denominators')
title(251,206,r'\textbf{(b)}\quad Local scaling $\varphi/r^2$')
key(16,186,'navy',r'$N_q/k$');key(88,186,'rust','$S$',',dashed');key(139,186,'teal','$T$',',dash pattern=on 1bp off 2bp')
rows=series('profile')
def thin(rows):
    return [z for i,z in enumerate(rows) if i<10 or i%12==0 or (16.9<z['r']<17.9 and i%3==0) or i==len(rows)-1]
X,Y=frame(32,220,32,169,[6,10,20,30,40,50],[-1,0,1,2,3,4,5],str,lambda u:'10^{'+str(u)+'}',None,(-1.5,6))
for k,c,style in [('T','teal',',dash pattern=on 1bp off 2bp'),('S','rust',',dashed'),('rate','navy','')]:
    path([(X(z['r']),Y(math.log10(z[k]))) for z in thin(rows[1:])],c,1.35,style)
label(126,5,r'Curvature $r$')
label(274,186,'Numerical boundary-value solution','navy','west')
X,Y=frame(284,446,32,169,[6,10,20,30,40,50],[.05,.06,.07,.08],str,lambda x:f'{x:.2f}',None,(.046,.082))
path([(X(z['r']),Y(z['ratio'])) for z in thin(rows)],'navy',1.5)
label(365,5,r'Curvature $r$')
label(391,127,'Drift beyond $r=20$','slate','center','profile.csv')
X,Y=frame(368,440,53,114,[20,35,50],[.0796,.0797],str,lambda x:f'{x:.4f}',None,(.07957,.07973))
path([(X(z['r']),Y(z['ratio'])) for z in thin([z for z in rows if z['r']>=20])],'rust',1.35)
finish()
store('labels.json',(json.dumps(labels,indent=2)+'\n').encode())
