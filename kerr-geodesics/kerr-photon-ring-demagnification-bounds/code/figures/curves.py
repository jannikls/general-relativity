"""Generate TikZ paths, for illustration only. Run in figures/."""
from math import *
from pathlib import Path
import csv
D={r['quantity']:(float(r['lower'])+float(r['upper']))/2 for r in csv.DictReader(open('../data/bounds.tsv'),delimiter='\t')}
def solve(f,l,h):
    for _ in range(60):
        m=(l+h)/2
        if f(m)>0:h=m
        else:l=m
    return (l+h)/2
def G(q):
    v=sqrt((4*q*q-1)/3)
    a,b=sqrt((v+q)/2),sqrt(v)
    for _ in range(7):a,b=(a+b)/2,sqrt(a*b)
    return pi/a
def path(k,pts):
    return r'\draw['+k+'] plot coordinates {'+' '.join('(%.4f,%.4f)'%(x,y) for x,y in pts)+'};\n'
def dot(k,x,y):
    return r'\fill['+k+'] (%.4f,%.4f) circle (2.4pt);\n'%(x,y)
def pole(r):return G((r*r+3)/(2*(r*r-3)))
lower=[];polar=[]
for j in range(251):
    t=j/50
    a=1-10**(-t)
    x=solve(lambda x:x**3-(1-a*a)*(3*x+2),0,2)
    r=solve(lambda r:r*r*(r-3)+a*a*(r+1),2.41,3)
    lower.append((t*38,50*G(.5+1/x)))
    polar.append((t*38,50*pole(r)))
s=path('navy',lower[:201])+path('navy,dashed',lower[200:])+path('wine',polar[:201])
s+=dot('wine',*polar[200])+dot('navy',*lower[200])+dot('navy',*lower[-1])
Path('cap.tex').write_text(s)
s=''
for a,k in [(.99,'wine'),(.9999,'navy')]:
    pts=[]
    for j in range(501):
        ang=180-40*(1-j/500)**2
        r=solve(lambda r:sqrt(r)*(r-3)-2*a*cos(radians(ang)),1,4)
        q=1.5*r*(r-1)**2/((r-1)**3+1-a*a)-1
        pts.append(((ang-140)*4.75,50*G(q)))
    s+=path(k,pts)+dot(k,*min(pts,key=lambda v:v[1]))
Path('ends.tex').write_text(s)
# Deficits in size and squared exponent
pts=[]
for j in range(201):
    r=3-(3-D['bound/polarR'])*j/200
    pts.append(((1-8*r**3/(27*(r*r-1)))*2000,(1-(pole(r)/pi)**2)*440))
s=path('navy',pts)
x=(1-D['model/Kerr/D'])*2000
s+=r'\draw[slate,densely dotted] (%.4f,0)--(%.4f,180);'%(x,x)+'\n'
for k,label in [('RN','RN'),('IE','Constrained slice'),('Bardeen','Bardeen'),('Kerr','Kerr and twin'),('Hayward','Hayward')]:
    y=(1-D['model/'+k+'/U'])*440
    color='navy' if k=='Kerr' else 'wine'
    if k=='Kerr':s+='\\draw[wine] (%.4f,%.4f) circle (4.4pt);\n'%(x,y)
    s+=dot(color,x,y)
    # Label the branches in an external key with leader lines.
    Y={'RN':16,'IE':37,'Bardeen':58,'Kerr':86,'Hayward':116}[k]
    s+=r'\draw[slate!65,thin] (%.4f,%.4f)--(202,%s)--(285,%s);'%(x+6,y,Y,Y)+'\n'
    s+=r'\node[right,text=%s,fill=white,inner sep=1pt] at (290,%s) {%s};'%(color,Y,label)+'\n'
Path('branch.tex').write_text(s)
s=''
for i,(k,label) in enumerate([('Schw','Schwarzschild'),('RN','RN'),('IE','Constrained slice'),('Bardeen','Bardeen'),('Kerr','Polar Kerr'),('Twin','Static twin'),('Hayward','Hayward')]):
    y=20+22*i
    w=(D['model/'+('Kerr' if k=='Twin' else k)+'/w']-.04)*9000
    a,b=[(D[f'finite/{k}/{j}/ratio']-.04)*9000 for j in range(2)]
    s+=r'\node[left] at (-5,%s) {%s};'%(y,label)+'\n'
    s+=r'\draw[slate!45] (%.4f,%s)--(%.4f,%s);'%(w,y,a,y)+'\n'
    s+=r'\draw[slate] (%.4f,%s)--++(0,9);'%(w,y-4.5)+'\n'
    s+=dot('navy',a,y)+r'\draw[wine,fill=white] (%.4f,%s) rectangle ++(4.5,4.5);'%(b-2.25,y-2.25)+'\n'
Path('points.tex').write_text(s)
