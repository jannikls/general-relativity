"""Write the three vector-figure TeX sources. Run in an empty directory."""
from math import sqrt, pi, tanh
from pathlib import Path
preamble=r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\pdfgentounicode=1
\pdfhorigin=0pt
\pdfvorigin=0pt
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,line join=round,line cap=round,
every node/.style={inner sep=1.5pt,font=\small,text=slate}]
\path[use as bounding box] (0,0) rectangle (440,184);
"""
out=[]
def save(name):
    Path(name+'.tex').write_text(preamble+'\n'.join(out)+r"""
\end{tikzpicture}}
\pdfpagewidth=\wd0
\pdfpageheight=\dimexpr\ht0+\dp0\relax
\shipout\box0
\end{document}
""")
    out.clear()
def xy(x,y):return f'({x:.4f},{y:.4f})'
def line(points,ink='slate',width=.8,extra=''):
    out.append(r'\draw['+ink+f',line width={width}pt'+extra+'] '+' -- '.join(xy(*pt) for pt in points)+';')
def label(x,y,t,col='slate',align='center',extra=''):
    out.append(r'\node[anchor='+align+',text='+col+extra+'] at '+xy(x,y)+' {'+t+'};')
def point(x,y,col='navy',size=2):
    out.append(r'\fill['+col+'] '+xy(x,y)+' circle ('+str(size)+'pt);')
def axes(x,y,w,h,top,xt,yt,xlabel,heading,ref=None):
    f=lambda u,v:(x+w*u,y+h*v/top)
    for v,t in yt:
        if v>0:line([f(0,v),f(1,v)],'slate!23',.45)
        label(x-4,f(0,v)[1],t,'slate','east')
    if ref:line([f(0,ref),f(1,ref)],'slate!70',.8,',dashed')
    line([f(0,top),f(0,0),f(1,0)],'slate',.8)
    for u,t in xt:
        X=x+w*u
        line([(X,y),(X,y-3)])
        label(X,y-10,t)
    label(x+w/2,10,xlabel)
    label(x-2,174,r'\textbf{'+heading+'}','navy','west')
    return f
ticks=[(0,'0'),(.25,'0.25'),(.5,'0.5'),(.75,'0.75'),(1,'1')]
def sector(c):
    s=sqrt(1-c*c)
    def g(m):
        u=m*pi*c
        return 1 if c==0 else u if c==1 else u/tanh(u/s)
    return (s**3,g(1),s**5,g(1)*(1-3*c*c/4),g(2)*(1+3*c*c)/8)
for i in range(2):
    f=axes(26+222*i,37,177,119,3.35,ticks,[(j,str(j)) for j in range(4)],r'Spin $\chi$',['(a)  Electric dipole','(b)  Electric Weyl tide'][i],1)
    for j in ([0,1] if not i else [2,3,4]):
        col=['navy','red','navy','red','slate'][j]
        line([f(k/240,sector(k/240)[j]) for k in range(241)],col,1.2,',dash pattern=on 4pt off 2pt' if j==4 else '')
        point(*f(1,sector(1)[j]),col)
    if i==0:
        label(*f(.31,1.68),r'$g_1$  transverse','red')
        label(*f(.4,.40),r'$s^3$  axial','navy')
    else:
        label(*f(.50,1.78),r'$G_1$','red')
        label(*f(.48,.25),r'$G_0$','navy')
        label(*f(.72,2.38),r'$G_2/8$','slate')
save('sectors')
label(28,174,r'\textbf{(a)  Tide fractions}','navy','west')
label(247,174,r'\textbf{(b)  Diagonal laboratories}','navy','west')
x,y,w,h=32,35,166,115
f=lambda a,b:(x+w*a,y+h*b)
r=1/(8*pi)
j=(8-1/pi)/(8-.25)
out.append(r'\fill[red!10] '+' -- '.join(xy(*p) for p in (f(0,0),f(1,0),f(j,1-j),f(0,r)))+' -- cycle;')
line([f(0,0),f(0,1),f(1,0),f(0,0)],'navy',1)
line([f(0,r),f(j,1-j)],'red',1.2)
label(23,y,'0')
label(23,y+h,'1')
label(x+w,y-10,'1')
label(x+w/2,11,r'$w_1$')
label(11,y+h/2,r'$w_2$')
label(81,91,r'$R_{\mathrm{ext}}>1$','navy')
line([(123,62),(123,48),f(.46,r-.46/32)],'red',.8)
label(123,68,r'$R_{\mathrm{ext}}=1$','red')
label(32,23,r'$w_0=1$','slate','west')
x,y,h=266,26,125
line([(x,y),(x,y+h)],'navy',1.1)
label(x-6,y,'0','slate','east')
label(x-6,y+h,'1','slate','east')
label(x-17,y+h/2,r'$w_2$')
for v,a,name,num in [(0,18,'Pole, axial','0'),(1/13,41,'Pole, transverse','1/13'),(25/52,84,'Equator, vertical','25/52'),(3/4,117,'Equator, radial','3/4'),(49/52,145,'Equator, azimuthal','49/52')]:
    yy=y+v*h
    line([(x,yy),(x+8,yy),(x+19,a),(x+24,a)],'slate!70',.8)
    point(x,yy,'red')
    label(x+28,a,name,'navy','west')
    label(430,a,'$'+num+'$','red','east')
save('weights')
f=axes(27,37,170,119,2.62,ticks,[(j,str(j)) for j in (0,1,2)]+[(2.4,'2.4')],r'$|x|=|\cos\theta|$','(a)  Leading coefficient')
def F(x):return (1-x*x)*(24-21*x*x+3*x**4)/10
line([f(i/200,F(i/200)) for i in range(201)],'navy',1.2)
line([f(0,F(.6)),f(.6,F(.6)),f(.6,0)],'red',.8,',dashed')
point(*f(.6,F(.6)),'red')
label(*f(.72,1.62),r'$x=3/5$','red')
label(*f(.25,1.60),r'$F(x)$','navy')
point(*f(0,F(0)))
point(*f(1,0))
f=axes(251,37,173,119,3,[(0,'0'),(.3,'0.05'),(.6,'0.1'),(1,r'$1/6$')],[(1,'1'),(2,'2'),(3,'3')],r'$M/r_0$','(b)  Scaled extremal ratios')
for val,table,col in [(2.4,[2.82749823,2.61816651,2.41831187,2.40180306,2.40001800],'navy'),(F(.6),[1.19053400,1.14743035,1.08460006,1.07780471,1.07705082],'red')]:
    line([f(0,val),f(1,val)],col+'!60',.8,',dashed')
    pts=[f(6/r,t) for r,t in zip([6,10,100,1000,100000],table)]
    for p in pts:point(*p,col,2.15)
label(*f(.48,2.10),r'Equator, vertical','navy')
label(*f(.51,.68),r'Minimum at $x=3/5$','red')
save('latitude')
