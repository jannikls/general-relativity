"""Generate and typeset the three vector plots in the current directory."""
from pathlib import Path
import math,subprocess
pre=r'''\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\usepackage[paperwidth=450pt,paperheight=172pt,margin=0pt]{geometry}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\pdfinfoomitdate=1
\pdftrailerid{}
\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{redink}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}
\noindent\begin{tikzpicture}[x=1pt,y=1pt,line cap=round,line join=round,
 every node/.style={text=slate,inner sep=1pt,font=\small},
 axis/.style={draw=slate,line width=.8pt},
 guide/.style={draw=slate!58,line width=.8pt,dash pattern=on 2pt off 3pt},
 primary/.style={draw=navy,line width=1.2pt},
 secondary/.style={draw=redink,line width=1.2pt},
 head/.style={font=\bfseries,text=navy,anchor=west}]
\path[use as bounding box] (0,0) rectangle (449,170);
\begin{pgfinterruptboundingbox}
'''
post=r'''\end{pgfinterruptboundingbox}
\end{tikzpicture}
\end{document}
'''
def render(name,s):
    Path(name+'.tex').write_text(pre+s+post)
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-no-shell-escape',name+'.tex'],check=True,stdout=subprocess.DEVNULL)
def curve(fn):
    return ' -- '.join('(%.5f,%.5f)'%fn(i/100) for i in range(101))
s=r'''
\node[head] at (6,159) {(a) \quad Plateau mass};
\node[head] at (234,159) {(b) \quad Homogeneous core};
\draw[axis] (30,139) -- (30,29) -- (209,29);
\foreach \x/\lab in {30/0,86/1,142/2,198/3}{
 \draw[axis] (\x,29)--++(0,-3) node[below] {$\lab$};}
\foreach \y/\lab in {29/0,63/0.5,97/1,131/1.5}{
 \draw[axis] (30,\y)--++(-3,0) node[left] {$\lab$};}
\node at (118,7) {Plateau radius $R$};
\node[navy,anchor=west] at (36,128) {$\inf\mathcal M$};
\draw[primary] (30,90.066)--(130.579,90.066)--(206,135.857);
\draw[secondary] (30,64.512)--(88.49,64.512);
\draw[secondary,dash pattern=on 3pt off 3pt] (88.49,64.512)--(130.579,90.066);
\draw[primary,fill=white] (130.579,90.066) circle (2.6);
\draw[secondary,fill=white] (88.49,64.512) circle (2.6);
\node[navy] at (75,101) {$B=1/3$};
\node[redink] at (59,54) {$B=1$};
\node[navy] at (173,94) {$R/2$};
\draw[axis] (267,139) -- (267,29) -- (443,29);
\foreach \y/\lab in {34/0.2,66/0.3,98/0.4,130/0.5}{
 \draw[axis] (267,\y)--++(-3,0) node[left] {$\lab$};}
\foreach \x/\lab in {267/0,352/0.5,437/1}{
 \draw[axis] (\x,29)--++(0,-3) node[below] {$\lab$};}
\draw[guide] (267,50)--(437,50);
\draw[secondary,line width=2pt] (271,34)--(271,50);
\draw[primary] PLOT;
\draw[primary,fill=white] (271,50) circle (2.4);
\node[redink,anchor=west] at (278,40) {Layer required};
\node[navy] at (306,74) {$J_\ell$};
\draw[axis] (301,67)--(277,53);
\node[navy] at (334,120) {$I(a)+a^2/D(a)$};
\node at (352,7) {Scale factor $a$};
'''
# Compute the core curve by Simpson integration at the stated scale.
def core(a):
    D=lambda x:math.sqrt(4+(x**6-1)/2048**2)
    xs=[a+(1-a)*i/200 for i in range(201)]
    I=(1-a)/600*sum(x/D(x)*(1 if i in (0,200) else 2 if i%2==0 else 4) for i,x in enumerate(xs))
    return 267+170*a,34+320*(I+a*a/D(a)-.2)
# Shared ray for both values of the cutoff after their respective knees.
s=s.replace('90.066','%.5f'%(29+34*math.sqrt(3/(.75+2/9)))).replace('130.579','%.5f'%(30+56*math.sqrt(3/(.75+2/9)))).replace('64.512','%.5f'%(29+34*math.sqrt(3/2.75))).replace('88.49','%.5f'%(30+56*math.sqrt(3/2.75)))
render('seeds',s.replace('PLOT',curve(core)).replace('(271,50) circle','(267,50) circle'))
lo,hi=.5,.75
for _ in range(70):
    m=(lo+hi)/2
    if 4*m<3*math.tanh(8*m/3):lo=m
    else:hi=m
render('sampling',r'''
\node[head] at (6,159) {(a) \quad Affine flow};
\node[head] at (234,159) {(b) \quad Longitudinal weights};
\draw[axis,->] (29,31)--(213,31) node[right] {$s$};
\draw[axis,->] (29,31)--(29,138) node[above] {$t$};
\foreach \dy in {-36,-18,18,36}{
 \draw[primary] (29,84+\dy) .. controls (91,84+\dy*.68) and (148,84+\dy*1.35) .. (200,84+\dy*1.1);}
\draw[primary,->] (29,84)--(200,84);
\draw[guide] (200,31)--(200,132);
\draw[secondary,->] (132,37)--(132,134);
\node[redink,anchor=west] at (139,136) {$q_s(t)$};
\node[navy] at (68,132) {$y>0$};
\node[left] at (25,84) {$0$};
\node[below] at (29,26) {$0$};
\node[below] at (132,26) {$s$};
\node[below] at (200,26) {$b$};
\node at (114,7) {Null rays at fixed $y$};
\draw[axis] (264,139)--(264,29)--(440,29);
\foreach \y/\lab in {29/0,81/0.5,133/1}{\draw[axis] (264,\y)--++(-3,0) node[left] {$\lab$};}
\foreach \x/\lab in {264/0,349/0.5,434/1}{\draw[axis] (\x,29)--++(0,-3) node[below] {$\lab$};}
\draw[secondary,dashed] (264,133)--(434,29);
\draw[primary] PLOT;
\node[redink] at (365,104) {$f=1-s/b$};
\node[navy] at (305,54) {$F$};
\node at (349,7) {Affine fraction $s/b$};
'''.replace('PLOT',curve(lambda x:(264+170*x,29+104*math.sinh(m*8*(1-x)/3)/math.sinh(m*8/3)))))
render('reversal',r'''
\node[head] at (6,159) {(a) \quad Inner bracket};
\node[head] at (237,159) {(b) \quad Rounding interval};
\draw[axis] (32,139)--(32,29)--(219,29);
\draw[guide] (32,81)--(217,81);
\draw[guide] (124,29)--(124,140);
\foreach \x/\lab in {32/-2,78/-1,124/0,170/1,216/2}{\draw[axis] (\x,29)--++(0,-3) node[below] {$\lab$};}
\foreach \y/\lab in {47/-1,81/0,115/1}{\draw[axis] (32,\y)--++(-3,0) node[left] {$\lab$};}
\node[navy] at (166,128) {$10^{15}F$};
\draw[primary] (38.118,127.71)--(124,81.026)--(199.118,40.353);
\draw[primary] (38.118,127.47)--(124,80.972)--(199.118,40.097);
\fill[navy] (38.118,127.615) circle (2.4);
\fill[redink] (199.118,40.224) circle (2.4);
\draw[secondary,fill=white] (124,81) circle (2.3);
\node at (124,7) {$10^{13}(a-a_c)$};
\draw[axis] (255,29)--(436,29);
\foreach \x/\lab in {258/-2,293/0,345.5/3,433/8}{\draw[axis] (\x,29)--++(0,-3) node[below] {$\lab$};}
\draw[guide] (258,29)--(258,135);
\draw[guide] (433,29)--(433,135);
\draw[secondary] (258,119)--(433,119);
\foreach \x in {258,433}{\draw[secondary,fill=white] (\x,119) circle (2.4);}
\node[redink] at (345,132) {Same rounded spin};
\draw[primary,line width=2pt] (273.4,79)--(310.85,79);
\foreach \x in {273.4,310.85}{\draw[primary] (\x,73)--(\x,85);}
\draw[guide] (293,29)--(293,74);
\node[navy,anchor=west] at (317,80) {Enclosure};
\node[navy] at (292,95) {$a_*$};
\fill[slate] (293,48) circle (1.8);
\node[anchor=west] at (301,48) {Center $a_c$};
\node at (345,7) {$10^{16}(a-a_c)$};
''')
