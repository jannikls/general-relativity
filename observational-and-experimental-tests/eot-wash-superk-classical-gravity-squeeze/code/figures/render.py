"""Render three vector plates from the released tables with pdfLaTeX and TikZ."""
from pathlib import Path
import math,csv,subprocess,tempfile
from scipy.stats import beta
def rows(s):return list(csv.DictReader(open('results/'+s+'.csv')))
navy,red,slate='navy','rust','slate'
def start(height):
 global lines
 lines=[r"""\documentclass{article}
\usepackage[paperwidth=458pt,paperheight=HEIGHTpt,margin=0pt,noheadfoot]{geometry}
\usepackage[T1]{fontenc}\usepackage{mathpazo,tikz}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\pagestyle{empty}\setlength{\parindent}{0pt}
\begin{document}\noindent
\begin{tikzpicture}[x=1pt,y=1pt,font=\small,text=slate,line cap=round,line join=round]
\path[use as bounding box] (0,0) rectangle (457,TOP);
\begin{pgfinterruptboundingbox}
""".replace('HEIGHT',str(height)).replace('TOP',str(height-4))]
def finish(name):
 lines.append(r'\end{pgfinterruptboundingbox}\end{tikzpicture}\end{document}')
 with tempfile.TemporaryDirectory() as d:
  p=Path(d)/'panel.tex';p.write_text('\n'.join(lines))
  result=subprocess.run(['pdflatex','-interaction=batchmode','-halt-on-error',p.name],cwd=d)
  log=p.with_suffix('.log').read_text()
  if result.returncode:print(log[-2200:]);result.check_returncode()
  assert '1 page,' in log and 'Overfull' not in log and 'Underfull' not in log
  Path('figures',name+'.pdf').write_bytes(p.with_suffix('.pdf').read_bytes())
def at(x,y):return '(%.4f,%.4f)'%(x,y)
def line(pts,c='slate',w=.85,opt=''):
 lines.append(r'\draw[%s,line width=%spt,%s] '%(c,w,opt)+'--'.join(at(*p) for p in pts)+';')
def label(x,y,t,c=slate,a='center',extra=''):
 lines.append(r'\node[inner sep=0pt,anchor=%s,text=%s,%s] at %s {%s};'%(a,c,extra,at(x,y),t))
def dot(x,y,c,shape=0,r=2):
 if shape==0:lines.append(r'\fill[%s] %s circle (%.3fpt);'%(c,at(x,y),r))
 elif shape==1:lines.append(r'\draw[%s,fill=white,line width=.9pt] %s rectangle %s;'%(c,at(x-r,y-r),at(x+r,y+r)))
 else:line([(x-r,y),(x,y+r),(x+r,y),(x,y-r),(x-r,y)],c,.85,'fill=white')
def xtick(x,y,t):
 line([(x,y),(x,y-3)]);label(x,y-11,'$'+str(t)+'$')
def grid(l,r,y,t):
 line([(l,y),(r,y)],'slate!20',.55);label(l-6,y,'$'+str(t)+'$',slate,'east')
def header(x,y,s):label(x,y,r'\textbf{'+s+'}',navy,'west','font='+r'\normalsize')
start(247)
header(5,232,'(a)  Newtonian residuals')
header(245,232,'(b)  Profiled torque score')
dat=rows('newton')
X=lambda v:44+172*math.log(v/40)/math.log(3400/40)
for i,(m,c) in enumerate(zip([120,18,54],[navy,red,slate])):
 y=181-58*i
 label(34,y,'$'+str(m)+r'\omega$',c,'east')
 for j in [-2,0,2]:
  line([(44,y+j*6.8),(216,y+j*6.8)],'slate!50' if not j else 'slate!20',.6)
 for z in dat[95*i:95*(i+1)]:
  dot(X(float(z['s_um'])),y+6.8*float(z['model_minus_data_pull']),c,0,1.14)
line([(44,36),(216,36)])
for t in [50,100,300,1000,3000]:xtick(X(t),36,t)
label(130,9,r'Tabulated gap ($\mu$m)')
X=lambda v:272+(v-18)*7.4
Y=lambda q:36+q*18.5
for t in [0,2,4,6,8]:grid(272,449,Y(t),t)
line([(272,36),(449,36)]);label(244,111,r'$\Delta Q$',slate,'center','rotate=90')
for t in range(20,43,5):xtick(X(t),36,t)
for i,(k,c,title) in enumerate(zip('GEY',[navy,red,slate],['Gaussian','Exponential','Yukawa'])):
 opt=['','dashed','densely dotted'][i]
 x=[251,319,400][i]
 line([(x,208),(x+12,208)],c,1.05,opt);label(x+15,208,title,c,'west','font='+r'\footnotesize')
 pts=[(X(float(z['R_um'])),Y(float(z['delta0']))) for z in rows('profiles') if z['kernel']==k and 17<=float(z['R_um'])<=44]
 lines.append(r'\begin{scope}\clip (272,35) rectangle (449,194);')
 line(pts,c,1.15,opt)
 lines.append(r'\end{scope}')
 dot(X([37.063855,34.89913,33.39310][i]),Y(3.84),c,i)
line([(272,Y(3.84)),(449,Y(3.84))],'slate!70',.7,'dash pattern=on 4pt off 3pt')
label(278,Y(3.84)+7,'$3.84$',slate,'west')
label(360,9,r'One-body width $R_0$ ($\mu$m)')
finish('torques')
start(235)
header(4,220,'(a)  Signal tail and tail ratio')
header(230,220,'(b)  Resolution near the crossing')
z=[a for a in rows('calibration') if a['kernel']=='G' and a['aux']=='normalized']
X=lambda r:37+7.6*(r-20)
Y=lambda y:36+50*math.log10(y/.001)
for v in [1,.1,.01,.001]:grid(37,205,Y(v),v)
for t in [20,25,30,35,40]:xtick(X(t),36,t)
for i,k in enumerate(['CLs','pR']):
 c=[navy,red][i]
 pts=[(X(float(a['R_um'])),Y(float(a[k]))) for a in z]
 line(pts,c,1.05,['','dashed'][i])
 for x,y in pts:dot(x,y,c,i,1.6)
label(107,169,r'$\mathrm{CL}_s$',navy)
label(88,108,r'$p_R$',red)
line([(37,Y(.05)),(205,Y(.05))],slate,.85,'densely dotted')
label(41,Y(.05)-7,'$0.05$',slate,'west')
line([(37,36),(205,36)])
label(121,9,r'Gaussian $R_0$ ($\mu$m)')
X=lambda r:274+(r-39)*159
Y=lambda y:36+(y-.028)*3620
for v in [.03,.04,.05,.06,.07]:grid(262,446,Y(v),v)
for t in [39,39.2,39.4,39.6,39.8,40]:xtick(X(t),36,t)
line([(262,36),(446,36)])
line([(262,Y(.05)),(446,Y(.05))],slate,.9,'densely dotted')
label(354,9,r'Gaussian $R_0$ ($\mu$m)')
def interval(x,y,u,v,i):
 c=[navy,red,slate][i]
 line([(x,Y(u)),(x,Y(v))],c)
 for t in (u,v):line([(x-2,Y(t)),(x+2,Y(t))],c)
 dot(x,Y(y),c,i,2.1)
for i,n in enumerate(['64','256','384']):
 x=261+64*i
 dot(x,201,[navy,red,slate][i],i,2.1)
 label(x+7,201,'$'+n+r'\,000$',[navy,red,slate][i],'west')
pts=[]
for a in z:
 r=float(a['R_um'])
 if r in [39,40]:pts.append((X(r),Y(float(a['CLs']))))
line(pts,navy,.85,'dashed')
for a in z:
 r=float(a['R_um'])
 if r in [39,40]:interval(X(r),*[float(a['CLs'+s]) for s in ('','_lo','_hi')],0)
def ci(k,n):return beta.ppf(.0125,k,n+1-k),beta.ppf(.9875,k+1,n-k)
for i,f in enumerate(['independent-toys','fine'],1):
 for a in Path('logs',f+'.txt').read_text().splitlines():
  if not a.startswith('test '):continue
  t=a.split();r=float(t[1]);n,h,j=map(int,[t[3],t[5],t[7]])
  if r<39:continue
  b,d=ci(j,n);e,g=ci(h,n)
  interval(X(r),j/h,b/g,d/e,i)
finish('calibration')
start(230)
header(5,214,'Necessary lower scales for the common Gaussian width')
X=lambda r:118+40.6*math.log10(r/.01)
for j in range(-2,6):
 x=X(10**j);line([(x,36),(x,175)],'slate!18',.6)
 xtick(x,36,'10^{'+str(j)+'}' if j not in [0,1] else str(10**j))
line([(118,36),(X(1e5),36)])
label(278,9,r'Width $R_0$ (nm)')
U=X(37063.855)
line([(U,36),(U,177)],slate,1,'dashed')
label(U,188,r'$\Delta Q=3.84$',slate)
for j,z in enumerate([a for a in rows('lower') if a['N']=='377']):
 y=154-45*j
 label(5,y+2,[r"Di\'osi--Penrose",'Local + LPF','Scalar + LVK'][j],navy,'west')
 for i,k in enumerate(['SK_white_nm','tied_nm']):
  r=float(z[k]);v=y+8-16*i;c=[navy,red][i]
  line([(X(r),v),(U,v)],c,1.05,['','dashed'][i])
  dot(X(r),v,c,i,2.25)
  label(X(r)-7,v,'$'+[('6.38','0.0446'),('26.2','0.505'),('4928','64.43')][j][i]+'$',c,'east')
for i,(x,t,c) in enumerate([(7,'White spectrum',navy),(134,r'Lorentzian at $c/R_0$',red)]):
 line([(x,188),(x+16,188)],c,1,['','dashed'][i]);dot(x,188,c,i,2.25);label(x+22,188,t,c,'west')
finish('scales')
