"""Write three standalone Palatino plots. Run in an empty figure directory."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import math,csv,sys
from fractions import Fraction
src=Path(sys.argv[1])
low=list(csv.DictReader(open(src/'cover.csv')))
more=list(csv.DictReader(open(src/'weyl.csv')))
def start(name,h):
 global out
 out=open(name+'.tex','w')
 def p(t):print(t,file=out)
 p(r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,amsmath,tikz}
\usepackage[paperwidth=470pt,paperheight="""+str(h)+r"""pt,margin=0pt]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{red}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\definecolor{teal}{RGB}{33,105,107}
\begin{document}
\begin{tikzpicture}[remember picture,overlay,shift={(current page.south west)},x=1pt,y=1pt,
 every node/.style={inner sep=0pt,font=\small,text=slate}]
""")
def end():
 print(r'\end{tikzpicture}\end{document}',file=out)
 out.close()
def pt(x,y):return f'({x:.3f},{y:.3f})'
def line(x,y,z,w,c='slate!45',a='.55'):
 draw([(x,y),(z,w)],c,a)
def draw(points,c='navy',a='1'):
 print(r'\draw[line width='+a+'pt,'+c+']'+'--'.join(pt(x,y) for x,y in points)+';',file=out)
def label(x,y,t,k='center',c='slate',f=r'\small'):
 print(r'\node[anchor='+k+',text='+c+',font='+f+'] at '+pt(x,y)+' {'+t+'};',file=out)
def dot(x,y,c='navy',d=1.8):
 print(r'\fill['+c+'] '+pt(x,y)+' circle ('+str(d)+'pt);',file=out)
def rect(x,y,u,v,c):
 print(r'\fill['+c+'] '+pt(x,y)+' rectangle '+pt(u,v)+';',file=out)
def title(x,y,t):
 label(x,y,t,'west','navy',r'\bfseries')
def legend(x,y,c,t):
 line(x,y,x+14,y,c,'1.2');label(x+18,y,t,'west')
def step(vals,edges,y,col,w):
 pts=[]
 for i,z in enumerate(vals):pts.extend([(edges[i],y(z)),(edges[i+1],y(z))])
 draw(pts,col,w)
colors=['navy','teal','red']
start('cover',294)
title(6,282,'A\\quad Closed overlap in the spin coordinate')
x=lambda a:34+404*a
l=x(165/557);h=x(12/37)
rect(l,208,h,262,'teal!13')
for a in [0,.5,.75,1]:
 label(x(a),202,'$'+str(a)+'$')
 line(x(a),211,x(a),215)
line(34,215,438,215)
line(34,250,h,250,'navy','1.5');dot(h,250)
line(l,231,438,231,'red','1.5');dot(l,231,'red')
dot(34,250);dot(34,250,'white',1.1);dot(438,231,'red');dot(438,231,'white',1.1)
label(40,261,'$0<a\\le 12/37$','west','navy')
label(430,241,'$165/557\\le a<1$','east','red')
line(l,227,l,210,'teal');line(h,245,h,210,'teal')
label(l-3,201,'$165/557$','east','teal')
label(h+3,201,'$12/37$','west','teal')
line(h+2,252,205,263,'teal')
label(210,263,'Width $579/20609$','west','teal')
label(458,214,'$a$')
line(6,188,464,188)
title(6,175,'B\\quad Small spin')
title(176,175,'C\\quad Row 269')
title(323,175,'D\\quad Extremal limit')
for i,c in enumerate(colors):
 label(182,140-30*i,'$C_'+str([1,3,5][i])+'$','west',c)
 label(288,140-30*i,'$\\ge '+['0.010339','0.009387','0.008435'][i]+'$','east',c)
 line(182,126-30*i,288,126-30*i,'slate!20')
label(235,47,'Global floors')
label(235,31,'at both poles')
Y=lambda v:42+math.log10(v)*24
for a,b in [(32,147),(344,459)]:
 for j in [-1,0,1,2,3,4,5]:
  y=42+j*24
  if j>4:continue
  line(a,y,b,y,'slate!23')
  if j in [-1,1,3]:label(a-4,y,'$10^{'+str(j)+'}$','east')
for i,b in enumerate([.035278259,.024819717,.008876542]):
 draw([(32+115*k/100,Y(b/(a**3*(1+a*a)**1.5))) for k in range(101) for a in [.016+(12/37-.016)*k/100]],colors[i],'1.15')
label(89,151,'$B_n/S(a)$')
label(32,7,'$0.016$');label(147,7,'$12/37$');label(88,7,'$a$')
draw([(344+115*k/100,Y(.323210+.000002455*4*(1-d)**2/d**2)) for k in range(101) for e in [10**(-4-5*k/100)] for d in [math.sqrt(e*(2-e))]],'red','1.25')
label(401,151,r'$0.323210+0.000002455/\kappa_-^2$')
label(344,7,'$10^{-4}$');label(452,7,'$10^{-9}$');label(400,7,'$1-a$')
end()
start('budget',306)
title(5,294,'A\\quad Scaled lower bounds on 65 closed cells')
styles=['slate','navy','slate!70,densely dashed','teal','navy!60,densely dotted','red','red!70,dashed']
for n in range(7):legend(44+n*59,275,styles[n],'$n='+str(n)+'$')
X=lambda v:40+410*v/(12/37)
Y=lambda v:103+v*2130
for j in range(8):
 line(40,Y(j/100),450,Y(j/100),'slate!25' if j else 'slate')
 label(34,Y(j/100),f'{j/100:.2f}','east')
edges=[X(float(Fraction(r['left']))) for r in low]+[450]
for i in [5,63]:
 rect(edges[i],99,edges[i+1],259,'navy!7')
def N(r,n):return (int(r['C0'])-n*(int(r['wPlus'])+int(r['wMinus'])))*1e-9
for n in range(7):
 step([N(r,n) for r in low],edges,Y,styles[n],'1.05' if n%2 else '.8')
for i,n in [(5,5),(5,6),(63,1),(63,3)]:
 dot((edges[i]+edges[i+1])/2,Y(N(low[i],n)),styles[n].split('!')[0],2.2)
for a in [0,.05,.1,.15,.2,.25,.3,12/37]:
 label(X(a),90,'$12/37$' if a>.31 else '$'+str(a)+'$')
line(5,77,465,77)
title(5,64,'B\\quad Row 5')
title(247,64,'C\\quad Row 63')
for i,x,ns in [(5,11,[5,6]),(63,253,[1,3])]:
 for n,y in zip(ns,[41,19]):
  col=styles[n].split('!')[0]
  label(x,y,'$n='+str(n)+'$','west',col)
  v=N(low[i],n)
  line(x+70,y,x+70+v*1670,y,col,'2')
  dot(x+70+v*1670,y,col)
  line(x+70,y-6,x+70,y+6)
  label(x+207,y,'$'+format(v,'.9f')+'$','east',col)
end()
start('channels',268)
title(5,256,'A\\quad One Weyl field across 40 supplementary cells')
legend(41,237,'navy','$m=+1/2$')
legend(133,237,'teal','$m=-1/2$')
legend(224,237,'red','Combined cost')
legend(346,237,'slate,dashed','Working bounds')
X=lambda v:39+(v-.32)*2045
Y=lambda v:123+v*660
for v in [0,.04,.08,.12,.16]:
 line(39,Y(v),448,Y(v),'slate!24')
 label(34,Y(v),f'{v:.2f}','east')
edges=[39+409*i/40 for i in range(41)]
for i,r in enumerate(more):
 a=float(Fraction(r['left']));p=Y(int(r['wPlus'])*1e-9/(a**3+a**5));t=Y(int(r['priceNano'])*1e-9)
 rect(edges[i]+.5,123,edges[i+1]-.5,p,'navy!73')
 rect(edges[i]+.5,p,edges[i+1]-.5,t,'teal!55')
step([int(r['priceNano'])*1e-9 for r in more],edges,Y,'red','1')
step([.148,.080],[39,X(.44),448],Y,'slate,dashed','1')
for a in [.32,.36,.4,.44,.48,.52]:label(X(a),112,f'{a:.2f}')
label(461,112,'$a$')
line(5,99,465,99)
title(5,86,'B\\quad Finite-temperature comparison at $J/D=1$')
X=lambda v:39+26*v
Y=lambda v:21+46*v
for v in [0,.5,1]:
 line(39,Y(v),247,Y(v),'slate!25');label(33,Y(v),str(v),'east')
for v in range(0,9,2):label(X(v),9,str(v))
label(259,9,'$X$')
line(39,Y(1),247,Y(1),'slate,dashed','1')
for c,f in [('navy',lambda u:u),('red',lambda u:max(0,2*u-1))]:
 draw([(X(i/20),Y(f(math.tanh(i/40)))) for i in range(161)],c,'1.15')
legend(274,67,'slate,dashed','Unit transmission $F/D=1$')
legend(274,46,'navy',r'$U=\tanh(X/2)$')
legend(274,25,'red',r'Lower bound $\max(0,2U-1)$')
end()
