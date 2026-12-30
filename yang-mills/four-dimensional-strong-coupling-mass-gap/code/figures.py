"""Produce the vector plates in a chosen output directory using pdfLaTeX."""
import sys,subprocess,tempfile,math
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).parent/'cert'))
from controls import powers
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
pre=r'''\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\definecolor{navy}{HTML}{14305C}
\definecolor{rust}{HTML}{983B24}
\definecolor{slate}{HTML}{455468}
\definecolor{grid}{HTML}{CCD5E2}
\definecolor{shade}{HTML}{EDF2F8}
\definecolor{teal}{HTML}{106B69}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
\pagestyle{empty}
\setbox0=\hbox{\begin{tikzpicture}[x=1bp,y=1bp,line cap=round,line join=round,every node/.style={inner sep=0pt,outer sep=0pt,slate,font=\fontsize{10}{12}\selectfont}]
'''
end=r'''\end{tikzpicture}}
\pdfpagewidth=\wd0\pdfpageheight=\dimexpr\ht0+\dp0\relax
\hoffset=-1in\voffset=-1in
\shipout\box0
\end{document}
'''
def make(name,body):
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        (d/'plate.tex').write_text(pre+body+end)
        p=subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode','plate.tex'],cwd=d,stdout=subprocess.PIPE)
        if p.returncode or any(w in p.stdout.lower() for w in [b'warning',b'overfull',b'underfull',b'missing character']):raise ValueError(p.stdout[-1800:])
        (out/(name+'.pdf')).write_bytes((d/'plate.pdf').read_bytes())

make('graph',r'''
\path (0,0) rectangle (442,153);
\node[navy,anchor=west] at (4,143) {\textbf{(a) \quad One plaquette}};
\node[navy,anchor=west] at (228,143) {\textbf{(b) \quad Two possible overlaps}};
\draw[grid] (217,6)--(217,150);
\fill[fill=shade] (21,51) rectangle (97,115);
\draw[grid,densely dashed,line width=1.6bp] (21,115)--(97,115);
\draw[teal,line width=2bp] (21,115)--(21,51);
\draw[navy,line width=2bp] (97,51)--(97,115);
\draw[rust,line width=2bp] (21,51)--(97,51);
\foreach \x in {21,97}{\foreach \y in {51,115}{\fill[slate] (\x,\y) circle(2bp);}}
\node at (59,124) {$A=1$};
\node[rust] at (59,41) {$D$};
\node[teal] at (11,83) {$B$};
\node[navy] at (107,83) {$C$};
\draw[->,slate,line width=.9bp] (121,83)--(141,83);
\draw[rust,line width=1.65bp] (155,83)--(198,83);
\fill[teal] (155,83) circle(4.3bp);
\fill[navy] (198,83) circle(4.3bp);
\node[teal] at (155,96) {$B$};
\node[navy] at (198,96) {$C$};
\node[rust] at (176.5,73) {$D$};
\node at (108,13) {Two sites and one label};
\fill[fill=shade] (251,77)--(302,119)--(357,110)--(302,101)--cycle;
\fill[fill=shade] (251,77)--(302,85)--(357,76)--(302,67)--cycle;
\foreach \y/\k in {119/0,101/1,85/2,67/3,49/4,31/5}{
\draw[navy,line width=.95bp] (251,77)--(302,\y);
}
\foreach \y/\z in {119/110,101/110,85/76,67/76}{
\draw[rust,line width=1.35bp] (302,\y)--(357,\z);}
\foreach \y/\k in {119/0,101/1,85/2,67/3,49/4,31/5}{\fill[navy] (302,\y) circle(5.5bp);\node[white] at (302,\y) {\scriptsize $\k$};}
\fill[teal] (251,77) circle(4.5bp);
\node[anchor=east,teal] at (243,77) {$o$};
\foreach \y in {110,76}{
\draw[teal,fill=white,line width=1.1bp] (357,\y) circle(4bp);}
\node[teal,anchor=west] at (367,110) {shared site};
\node[teal,anchor=west] at (367,76) {shared site};
\draw[grid] (310,49)--(325,49)--(325,31)--(310,31);
\node[anchor=west] at (335,40) {unpaired};
\node at (332,11) {Root and six neighbors};
''')
make('return',r'''
\path (0,0) rectangle (442,160);
\node[anchor=west,navy] at (3,149) {\textbf{(a) \quad Ordinary return}};
\node[anchor=east] at (437,149) {Average over cyclic cuts};
\draw[grid] (3,79)--(438,79);
\foreach \x in {19,426} {\draw[grid,dashed] (\x,88)--(\x,130);}
\draw[navy,line width=3bp] (19,112)--(253,112);
\draw[rust,line width=3bp] (253,112)--(426,112);
\node[navy] at (136,125) {$132$ unweighted turns};
\node[rust] at (339,125) {$k$ tested turns};
\foreach \x in {19,253,426} {\draw[navy,fill=white,line width=1bp] (\x,112) circle(3.4bp);}
\node at (136,97) {Projected row maximum};
\node at (339,97) {Lifted column sum};
\node[anchor=west,navy] at (3,65) {\textbf{(b) \quad Prescribed signature}};
\node[anchor=east] at (437,65) {Fix both lifted endpoints};
\draw[navy,line width=3bp] (19,31)--(426,31);
\draw[teal,line width=3bp] (117,31)--(328,31);
\foreach \x in {19,117,328,426} {\draw[navy,fill=white,line width=1bp] (\x,31) circle(3.4bp);}
\node[navy] at (68,45) {$14$ turns};
\node[teal] at (222,45) {$k$ tested turns};
\node[navy] at (377,45) {$14$ turns};
\node at (68,13) {$\sqrt{R_{14}}$};
\node at (222,13) {Operator norm on the cover};
\node at (377,13) {$\sqrt{R_{14}}$};
''')

def Z(n,b):
    return float(powers(n,b,18,0)[0][0,0])
def xy(x,y):return f'({36+332*x:.4f},{26+54*y:.4f})'
body=r'''
\path (0,0) rectangle (442,181);
\node[anchor=west,navy] at (5,172) {\textbf{Common lower bound} \quad $\log r(\beta)$};
\draw[navy,line width=1.6bp] (281,172)--(301,172);
\node[anchor=west,navy] at (306,172) {$\mathrm{SU}(3)$};
\draw[rust,line width=1.6bp,densely dashed] (361,172)--(381,172);
\node[anchor=west,rust] at (386,172) {$\mathrm{SU}(2)$};
'''
for y in [0,.5,1,1.5,2]:
    body+=r'\draw[grid,line width=.45bp] '+xy(0,y)+'--'+xy(1.15,y)+';\n'
    body+=r'\node[anchor=east] at '+xy(-.025,y)+' {$'+str(y)+'$};\n'
body+=r'\draw[slate,line width=.7bp] (36,149)--(36,26)--(418,26);'
for x in [.2,.4,.6,.8232,1,1.15]:
    body+=r'\draw[slate] '+xy(x,0)+'--'+xy(x,-.06)+';'
    body+=r'\node at '+xy(x,-.245)+' {$'+str(x)+'$};'
body+=r'\node at (435,26) {$\beta$};'
for n,endpoint,r,col in [(3,'1.150',1.0001,'navy'),(2,'0.8232',1.00005,'rust')]:
    b=Fraction(endpoint)
    z=Z(n,b)
    points=[]
    for i in range(221):
        t=Fraction(1,8)+(b-Fraction(1,8))*i/220
        points.append(xy(float(t),math.log(r*float(b/t)*Z(n,t)/z)))
    body+='\\draw['+col+',line width=1.6bp'+(',densely dashed' if n==2 else '')+'] plot coordinates {'+' '.join(points)+'};\n'
    body+=r'\fill['+col+'] '+points[-1]+r' circle(2.5bp);'
make('rates',body)
