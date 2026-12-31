"""Generate three Palatino vector plots from the contour, polar bounds and radial symbol."""
from pathlib import Path
from math import log10,sqrt
import subprocess
head=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\usetikzlibrary{arrows.meta}
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\pagestyle{empty}
\begin{document}
\setbox0=\hbox{\begin{tikzpicture}[x=1pt,y=1pt,line cap=round,line join=round,>=Latex,
every node/.style={inner sep=1.5pt,text=navy},line width=1pt]
"""
end=r"""\end{tikzpicture}}
\pdfpagewidth=\wd0
\pdfpageheight=\ht0
\advance\pdfpageheight by \dp0
\pdfhorigin=0pt
\pdfvorigin=0pt
\shipout\box0
\end{document}
"""
def render(name,h,body):
    t=head+r'\path[use as bounding box] (0,0) rectangle (422,'+str(h)+');\n'+body+'\n'+end
    Path(name+'.tex').write_text(t)
    subprocess.run(['pdflatex','-halt-on-error','-interaction=nonstopmode',name+'.tex'],check=True,stdout=subprocess.PIPE)
    assert not any(x in Path(name+'.log').read_text() for x in ('Warning','Overfull','Underfull'))
render("continuation",161,r"""
\draw[slate!58,thin,->] (10,38) -- (414,38) node[above left] {$\mathrm{Re}\,r$};
\draw[slate!65,thin,->] (68,38) -- (68,72) node[above] {$\mathrm{Im}\,r$};
\draw[red,->] (383,38) arc[start angle=0,end angle=90,x radius=178pt,y radius=117pt];
\draw[red,->] (205,155) arc[start angle=90,end angle=180,x radius=178pt,y radius=117pt];
\draw[navy,->] (383,38) -- (299,38);
\draw[navy,->] (299,38) arc(0:180:23pt);
\draw[navy,->] (253,38) -- (149,38);
\draw[navy,->] (149,38) arc(0:180:23pt);
\draw[navy,->] (103,38) -- (27,38);
\foreach \x/\lab in {126/{r_-},276/{r_+}}{
  \fill[navy] (\x,38) circle(2.4pt);
  \node[below=4pt] at (\x,38) {$\lab$};}
\node[below=4pt] at (68,38) {$0$};
\node at (126,75) {inner crossing};
\node at (276,75) {outer crossing};
\node[text=red,fill=white] at (306,132) {outgoing at infinity};
\node[text=red] at (119,103) {current $\times\,e^{-4\pi\omega}$};
\node[text=slate] at (63,8) {$r<r_-$};
\node[text=slate] at (205,8) {$r_-<r<r_+$};
\node[text=slate] at (344,8) {$r>r_+$};
""")
def mark(x,y,j):
    p=f'({x:.3f},{y})'
    if j==0:return r'\fill[navy] '+p+' circle(3.1pt);'
    if j==1:return r'\draw[red,fill=white,line width=1.2pt] '+p+' ++(-2.8,-2.8) rectangle ++(5.6,5.6);'
    return r'\fill[slate] '+p+' ++(0,4) -- ++(4,-7) -- ++(-8,0) -- cycle;'
def xx(v):return 65+(12+log10(v))*26.4
t=[r'\node at (26,153) {$a/M$};']
for k in range(0,13,2):
    x=xx(10**(-k))
    t.append(r'\draw[slate!30,line width=.45pt] '+f'({x},26) -- ({x},137);')
    t.append(r'\node[below] at '+f'({x},22) '+r'{$10^{'+str(-k)+'}$};')
for i,(a,S,O,T) in enumerate([(0.500,1.94884,.005704,.002960),(.900,.366996,2.269e-5,8.77e-10),(.956,.328072,4.945e-6,5.34e-12),(.990,.310186,2.121e-6,1.453e-9)]):
    y=125-29*i
    t.append(r'\node at '+f'(26,{y})'+r' {$'+f'{a:.3f}'+r'$};')
    t.append(r'\draw[slate!45,line width=.45pt] '+f'(56,{y}) -- (408,{y});')
    for j,v in enumerate([S,O,T]):
        t.append(mark(xx(v),y,j))
for j,(x,label) in enumerate([(67,'direct sum $S$'),(168,'complement $O$'),(306,'higher modes $T$')]):
    t+=[mark(x,153,j),r'\node[anchor=west] at '+f'({x+7},153)'+' {'+label+'};']
render('loss',165,'\n'.join(t))
t=[r"""
\draw[slate,->,line width=.8pt] (36,30) -- (407,30) node[below] {$r/r_-$};
\draw[slate,->,line width=.8pt] (36,30) -- (36,181) node[above] {$F_r/F_0$};
\foreach \x/\v in {36/0,123/0.25,210/0.50,297/0.75,384/1}{
 \draw[slate,line width=.8pt] (\x,30) -- ++(0,-3) node[below=1pt] {$\v$};}
\foreach \y/\v in {63/0.5,96/1,129/1.5,162/2}{
 \draw[slate!32,line width=.45pt] (36,\y) -- (384,\y);
 \node[anchor=east] at (32,\y) {$\v$};}
\draw[slate,dashed,line width=.9pt] (36,96) -- (390,96);
"""]
for n,(a,color,dash) in enumerate([(.5,'navy','solid'),(.9,'slate','densely dashed'),(.99,'red','solid')]):
    d=sqrt(1-a*a);lam=(1-d)/(1+d)
    def pt(z):return f'({36+348*z:.3f},{30+66*(1-z)*(1+z)**2/(1-lam*z):.3f})'
    style=f'{color},{dash},line width=1.1pt'
    t.append(r'\draw['+style+'] '+' -- '.join(pt(i/180) for i in range(181))+';')
    t.append(r'\fill['+color+'] '+pt((sqrt(5+4*lam)-1)/2)+' circle(2.5pt);')
    x=87+103*n
    t.append(r'\draw['+style+'] '+f'({x},185) -- ++(20,0) node[anchor=west,text={color}] '+r' {$a='+f'{a:.3f}'+'$};')
render('pocket',200,'\n'.join(t))

