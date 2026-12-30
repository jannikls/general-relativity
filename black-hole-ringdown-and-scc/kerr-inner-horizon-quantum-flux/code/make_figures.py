"""Generate three standalone vector plates directly from the signed tables using TikZ."""
from pathlib import Path
import math,csv,subprocess,tempfile,os,sys,json
from fractions import Fraction as Q
D=Path(__file__).resolve().parent
data=(D/'code' if (D/'code').exists() else D)/'data'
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
positive=load('positive');paired=load('brackets')
start('brackets',142)
X=lambda a:67+4.14*a
for a in range(0,91,15):
    line(X(a),32,X(a),117)
    label(X(a),21,'$'+str(a)+r'^\circ$')
label(252,6,r'Colatitude $\theta$')
for i,r in enumerate(paired):
    s=r['spin']; y=100-i*29
    left,right=sorted(int(r[k]) for k in ('degrees','opposite_degrees'))
    good={int(v['degrees']) for v in positive if v['spin']==s}|{right}
    label(3,y,'$a='+s+'$','navy','west','brackets.tsv')
    line(X(0),y,X(90),y,'grid',.75)
    line(X(left),y,X(right),y,'slate',1.8)
    for a in sorted(good):dot(X(a),y,'navy',0,3.2)
    for a in {0,left}:dot(X(a),y,'rust',3,3.1)
dot(69,133,'rust',3,3);label(80,133,r'$\mathcal{T}<0$','rust','west')
dot(163,133,'navy',0,3.1);label(174,133,r'$\mathcal{T}>0$','navy','west')
line(252,133,271,133,'slate',1.8);label(280,133,'Open crossing bracket','slate','west')
finish()
start('spectrum',215)
def curve(vals,c,style,marker):
    for (x,y),(u,v) in zip(vals,vals[1:]):line(x,y,u,v,c,1,style)
    for x,y in vals:dot(x,y,c,marker,1.9)
label(6,206,r'\textbf{(a)}\quad Partial sums, $a=0.90$','navy','west','partial.tsv')
label(244,206,r'\textbf{(b)}\quad Sectoral bands, $\theta=90^\circ$','navy','west','modes.tsv')
x=lambda a:31+35.5*a
y=lambda v:104+v*2.7
for v in range(-20,21,10):
    line(26,y(v),214,y(v),'slate' if not v else 'grid',.6 if not v else .4)
    label(21,y(v),'$'+str(v)+'$','slate','east')
for i in range(6):
    label(x(i),23,'$'+str(i)+'$')
    line(x(i),32,x(i),35,'slate')
line(26,35,214,35,'slate');line(26,35,26,173,'slate')
label(120,7,r'Degree cutoff $L$')
for t,tag,c,m,style,xx,tit in [(90,'','navy',0,'',30,r'$90^\circ$'),(60,'','rust',3,',dashed',89,r'$60^\circ$'),(90,'m0_','slate',4,',dotted',148,'$m=0$')]:
    vals=[(x(int(r['L'])),y(float(sum(Q(r[tag+k]) for k in ('lower','upper'))*500000))) for r in load('partial') if r['spin']=='0.90' and int(r['angle_deg'])==t]
    curve(vals,c,style,m)
    line(xx,186,xx+14,186,c,1,style);dot(xx+7,186,c,m);label(xx+20,186,tit,c,'west','partial.tsv')
x=lambda a:272+(a-6)*7.25
y=lambda v:48+(math.log10(v)+1.2)*48
for i in (-1,0,1):
    line(267,y(10**i),451,y(10**i))
    label(261,y(10**i),['$1$','$10$','$0.1$'][i],'slate','east')
for i in range(6,31,4):
    label(x(i),23,'$'+str(i)+'$');line(x(i),32,x(i),35,'slate')
line(267,35,451,35,'slate');line(267,35,267,173,'slate')
label(360,7,r'Degree $\ell=m$')
for s,c,m,style,xx in [('0.90','navy',0,'',264),('0.95','rust',3,',dashed',330),('0.99','slate',4,',dotted',396)]:
    vals=[(x(int(r['ell'])),y(float((Q(r['lower'])+Q(r['upper']))*500000))) for r in load('modes') if r['spin']==s and r['ell']==r['m'] and r['degrees']=='90']
    curve(vals,c,style,m)
    line(xx,186,xx+14,186,c,1,style);dot(xx+7,186,c,m);label(xx+19,186,'$'+s+'$',c,'west','modes.tsv')
finish()
start('margins',206)
values=[]
for r in positive:
    if r['degrees']=='90' or (r['spin'],r['degrees']) in [('0.90','60'),('0.95','45')]:
        values.append((r['spin'],int(r['degrees']),Q(r['full_charge']),Q(r['T5_lower'])+Q(r['panel_lower']),False))
for r in paired:
    neg=r['bound_type']=='absolute'
    prebound=-Q(r['T_upper'])+Q(r['cap']) if neg else Q(r['T5_lower'])
    values.append((r['spin'],int(r['degrees']),Q(r['cap']),prebound,neg))
assert len(values)==8
X=lambda k:96+(k+3)*60
for k in range(-3,3):
    line(X(k),32,X(k),181)
    label(X(k),20,'$10^{'+str(k)+'}$')
label(273,6,r'Flux magnitude in units of $10^{-6}\hbar/M^4$')
for i,(s,t,a,b,neg) in enumerate(sorted(values)):
    y=172-17*i-(i>=3)*5-(i>=6)*5
    assert b>a>0
    if i in (0,3,6):label(1,y,'$a='+s+'$','navy','west','positive.tsv, brackets.tsv')
    label(75,y,'$'+str(t)+r'^\circ$','slate','east','positive.tsv, brackets.tsv')
    xp,xq=[X(math.log10(float(v*10**6))) for v in (a,b)]
    line(xp,y,xq,y,'slate',.8)
    dot(xp,y,'rust',3 if neg else 2,2.4);dot(xq,y,'navy',0,2.6)
for i in (0,1):line(1,127-i*56,452,127-i*56,'grid',.4)
for xx,c,m,t in [(93,'rust',3,'Absolute cap'),(198,'rust',2,'Loss cap'),(279,'navy',0,'Finite distance to zero')]:
    dot(xx,197,c,m,2.45);label(xx+10,197,t,c,'west')
finish()
store('labels.json',(json.dumps(labels,indent=2)+'\n').encode())
