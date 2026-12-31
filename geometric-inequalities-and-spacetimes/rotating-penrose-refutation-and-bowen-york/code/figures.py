"""Produce the three vector plates from the decimal proposals and the enclosures.
Run in a working copy at the archive root. Requires NumPy and pdfLaTeX with TikZ.
Plot coordinates use ordinary floating point only after forming the differences.
"""
from pathlib import Path
from decimal import Decimal as D
import numpy as np
from numpy.polynomial.legendre import legval,leggauss
import re,subprocess
from math import log10,sqrt
out=Path('figures')
out.mkdir(exist_ok=True)
raw=Path('data/arm.log').read_text().split('PASS')[0]
values={s:D(c) for s,c in re.findall(r'^(?:J=)?([0-9.]+|extreme) .* C=\[([0-9.]+)',raw,re.M)}
base=r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=458pt,paperheight=175pt,margin=0pt]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{HTML}{14305C}
\definecolor{rust}{HTML}{8C2D19}
\definecolor{slate}{HTML}{4A5568}
\begin{document}
\noindent\begin{tikzpicture}[x=1pt,y=1pt,inner sep=0pt,outer sep=0pt,line join=round,line cap=round]
\path[use as bounding box] (0,0) rectangle (457,174);
"""
ops=[]
def finish(name):
    (out/(name+'.tex')).write_text(base+'\n'.join(ops)+r'\end{tikzpicture}\end{document}'+'\n')
    subprocess.run(['pdflatex','-halt-on-error','-interaction=batchmode',name+'.tex'],cwd=out,check=True)
    ops.clear()
def line(a,b,c='slate',w=.85):
    ops.append(r'\draw[%s,line width=%spt] (%.4f,%.4f)--(%.4f,%.4f);'%(c,w,*a,*b))
def lab(x,y,t,col='slate',anchor='center',style=r'\small'):
    ops.append(r'\node[anchor=%s,text=%s,font=%s] at (%.4f,%.4f) {%s};'%(anchor,col,style,x,y,t))
def curve(xs,ys,c):
    ops.append(r'\draw[%s,line width=1.15pt] '%c+'--'.join('(%.4f,%.4f)'%(x,y) for x,y in zip(xs,ys))+';')
def dot(x,y,c='navy',r=2.3):
    ops.append(r'\fill[%s] (%.4f,%.4f) circle (%.2fpt);'%(c,x,y,r))
def axes(a,b,xt,yt,title,foot):
    for y,t in yt:
        line((a,y),(b,y),'slate!22',.8)
        lab(a-6,y,'$'+t+'$',anchor='east')
    for x,t in xt:
        line((x,33),(x,29))
        lab(x,20,'$'+t+'$')
    line((a,33),(b,33))
    line((a,33),(a,146))
    lab(a,164,title,'navy','west',r'\bfseries')
    lab((a+b)/2,6,foot)
def key(x,y,c,t):
    line((x,y),(x+18,y),c,1.15)
    lab(x+23,y,t,c,'west')
X=lambda z:127+91*z
Y=lambda v:33+(v-.8)*200
axes(36,218,[(X(z),str(z)) for z in [-1,0,1]],[(Y(v),'%.1f'%v) for v in [.8,1,1.2,1.3]],'Marginal radius '+r'$\rho/(2m)$',r'$z=\cos\theta$')
colors=['slate,densely dotted','navy,dashed','rust']
x,w=leggauss(100)
z=np.linspace(-1,1,181)
for i,n in enumerate(['rt21','rt23','rt33']):
    l,e,d,*cs=map(float,Path('inputs/'+n+'.in').read_text().split())
    norm=w@np.exp(legval(x,[0]*int(l)+[e/5]))/2
    curve(X(z),Y(np.exp(legval(z,cs))/norm),colors[i])
X=lambda v:298+58*v
axes(298,443,[(X(t),str(t)) for t in [0,1,2]],[],'Excess area',r'$100\,[A/(16\pi m^2)-1]$')
for i,(l,e) in enumerate([(2,1),(2,3),(3,3)]):
    c=colors[i].split(',')[0]
    v=float(D(re.search('rt%d%d .*area_ratio=\\[([0-9.]+)'%(l,e),raw)[1])-1)*100
    y=128-36*i
    lab(290,y,'$(%d,0.%d)$'%(l,e),c,'east')
    line((298,y),(X(v),y),colors[i],1.2)
    dot(X(v),y,c)
    lab(max(321,X(v)),y+11,'$%.6f$'%v,c)
finish('cuts')
X=lambda j:33+91*(log10(j)-2)
Y=lambda v:33+(v+15)*6.8
axes(33,215,[(X(10**i),'10^%d'%i) for i in [2,3,4]],[(Y(y),str(y)) for y in [-15,-10,-5,0]],'High spin',r'$j$ (logarithmic scale)')
line((33,Y(0)),(215,Y(0)),'slate,dashed')
lab(215,164,r'$10^6[C(j)-C(\infty)]$','slate','east')
for keyj,v in values.items():
    if keyj!='extreme' and float(keyj)>=100:
        dot(X(float(keyj)),Y(float((v-values['extreme'])*D(10)**6)),'navy',2.4)
lab(85,86,r'$j=286.51970$','navy')
line((X(286.51970),Y(-13.9)+4),(85,78),'navy')
X=lambda v:356+85*v
Y=lambda v:38+5.25*v
axes(271,441,[(X(t),str(t)) for t in [-1,-.5,0,.5,1]],[(Y(y),str(y)) for y in [0,5,10,15,20]],'Local scale',r'$t=(j-j_0)/0.0005$')
lab(441,164,r'$10^{18}[C(j)-C(j_0)]$','slate','east')
for j in ['286.5192','286.51945','286.51970','286.51995','286.5202']:
    t=float((D(j)-D('286.51970'))/D('.0005'))
    v=float((values[j]-values['286.51970'])*D(10)**18)
    dot(X(t),Y(v),'rust',2.6)
finish('deficit')
X=lambda h:33+360*h
Y=lambda v:33+71*(v-1)
axes(33,213,[(X(t),str(t)) for t in [0,.2,.4,.5]],[(Y(y),str(y)) for y in [1,1.5,2,2.5]],'Weighted sixth moment',r'$h=G-1$')
t=np.linspace(0,sqrt(.5),201)**2
curve(X(t),Y(1+t+np.sqrt(t*(2+t))),'rust,dashed')
curve(X(t),Y(np.minimum(1.5*(1+t),1+np.sqrt(.75*t*(1+t))+1.5*t)),'navy')
key(43,136,'rust,dashed',r'$Q_{\rm crit}$')
key(43,119,'navy',r'$Q_{\rm upper}$')
X=lambda v:294+(v-1.4)*49
axes(294,441,[(X(t),str(t)) for t in [1.5,2.5,3.5,4.0]],[],'Rotation plus quadrupole',r'$10^3(\mathcal R-1)$')
for i,(m,r) in enumerate([(1.62124152457,0),(2.2,.033),(4,.042)]):
    y=56+35*i
    c='navy' if i==0 else 'rust'
    lab(284,y,r'$\epsilon=%s$'%[0,.1,.2][i],c,'east')
    line((X(1.4),y),(441,y),'slate!22',.8)
    if i:
        for e in [-1,1]:line((X(m+e*r),y-6),(X(m+e*r),y+6),c,1.1)
        line((X(m-r),y),(X(m+r),y),c,1.2)
    else:dot(X(m),y,c)
finish('twist')

