"""Generate an original diagram from the formula and raw binned counts only."""
import numpy as np
from math import log10
from guard import match
match('hist.tsv','evidence/hist.tsv')
n=np.loadtxt('hist.tsv')
if not (n.shape==(120,100) and n.sum()==6827 and n[:40,:50].sum()==0): raise ValueError('src/figure.py verification failed at original line 5')
ink='#102941'; soft='#456075'; teal='#047768'; gold='#a84120'; hair='#d8e2eb'
out=open('diagnostic.svg','w')
def put(s):print(s,file=out)
def text(x,y,s,size=16,c=ink,weight=400,anchor='start'):
    put(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Helvetica,Arial,sans-serif" font-weight="{weight}" font-size="{size}" fill="{c}">{s}</text>')
def line(x,y,u,v,c=hair,w=1):
    put(f'<path d="M {x} {y} L {u} {v}" stroke="{c}" stroke-width="{w}"/>')
def box(x,y,w,h,c):
    put(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
put('<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="622" viewBox="0 0 1160 622" role="img"><title>Twisted rotating family and GW241011 component fit</title><desc>Left, minus delta approaches one. Right, all samples with negative primary kappa have positive secondary kappa.</desc>')
box(0,0,1160,622,'#ffffff')
text(42,44,'Quadrupole sign test',29,ink,700)
text(42,75,'Twisted Bianchi–Dibitetto–Morales–Ruipérez family, reduced Bianchi–Lochet–Panella moments, M &gt; 0, J ≠ 0.',18,soft)
line(42,95,1118,95)
text(42,130,'A   Twisted family at fixed gap',20,ink,700)
text(611,130,'B   GW241011    /    Two free coefficients',20,ink,700)
text(42,159,'Magnitude of the deviation from Kerr, −δκ',16,soft)
text(611,159,'Secondary deviation, δκ₂',16,soft)
def X(x):return 96+(x-.08)/.92*428
def Y(v):return 461-270*log10(v)/3
for g in [1,5,10,100,500,1000]:
    line(96,Y(g),524,Y(g))
    text(84,Y(g)+5,str(g),15,soft,400,'end')
for x in [.1,.25,.5,.75,1]:
    line(X(x),191,X(x),461)
    text(X(x),485,str(x),15,soft,400,'middle')
line(X(.5),191,X(.5),461,teal,1.3)
line(96,Y(500),524,Y(500),gold,1.3)
text(518,Y(500)-7,'LVK prior boundary',14,gold,500,'end')
path=' '.join('%.2f,%.2f'%(X(x),Y((1+3*x)/(4*x**3))) for x in np.linspace(.08,1,700))
put(f'<polyline points="{path}" fill="none" stroke="{teal}" stroke-width="4"/>')
put(f'<circle cx="{X(.5)}" cy="{Y(5)}" r="5" fill="{teal}"/><circle cx="524" cy="461" r="5" stroke="{teal}" stroke-width="3" fill="white"/>')
text(X(.5)+12,Y(5)-11,'x = 0.5',15,teal,700)
text(310,518,'Radius ratio  x = rS / rB',17,ink,600,'middle')
def U(x):return 678+(x+3)*72
def V(y):return 326-y*.27
box(678,V(-1),144,461-V(-1),'#fff0e7')
for v in [-500,-250,0,250,500]:
    line(678,V(v),1110,V(v))
    text(666,V(v)+5,str(v),15,soft,400,'end')
for u in range(-3,4):
    line(U(u),191,U(u),461)
    text(U(u),485,str(u),15,soft,400,'middle')
for i,j in zip(*np.nonzero(n)):
    color=gold if i<40 else teal
    r=min(2.35,.76+.42*n[i,j]**.5)
    put(f'<circle cx="{U(-3+(i+.5)*.05):.2f}" cy="{V(-500+(j+.5)*10):.2f}" r="{r:.2f}" fill="{color}"/>')
line(U(-1),191,U(-1),461,gold,1.4)
line(678,V(-1),1110,V(-1),gold,1.4)
text(750,380,'Both κ &lt; 0',15,gold,600,'middle')
text(750,404,'0 rows',17,gold,700,'middle')
text(894,518,'Primary deviation  δκ₁',17,ink,600,'middle')
line(42,541,1118,541)
text(42,569,'A   Formal slow rotation gives δκ below −1. The endpoint is a limit.',16,soft)
text(42,595,'B   LVK, Zenodo 17343574. Dots mark occupied bins of 6,827 rows before weighting. An empty bin does not bound its probability.',16,soft)
put('</svg>')
