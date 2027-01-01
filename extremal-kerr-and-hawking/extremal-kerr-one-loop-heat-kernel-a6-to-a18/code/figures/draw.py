"""Write the three vector plates from the machine-readable results, from the package root."""
if not __debug__: raise SystemExit("Disable optimized Python before verification")
from pathlib import Path
import math,csv,json,re
files=Path('figures')
fields=json.load(open('certificates/summary.json'))['fields']
colors=['navy','rust','slate']
labels=['Scalar','Weyl pair','Photon']
keys='sdp'
def begin(h):
 global out
 out=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=466pt,paperheight=HEIGHTpt,margin=0pt]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\begin{document}
\noindent\begin{tikzpicture}[x=1pt,y=1pt,line cap=round,line join=round,inner sep=0pt,font=\small]
\path[use as bounding box] (0,0) rectangle (466,HEIGHT);
""".replace("HEIGHT",str(h))]
def end(file):
 out.append(r'\end{tikzpicture}\end{document}')
 (files/(file+'.tex')).write_text('\n'.join(out)+'\n')
def point(x,y):return '(%0.3f,%0.3f)'%(x,y)
def line(pts,style='slate!30,line width=.45pt'):
 out.append(r'\draw['+style+'] '+'--'.join(point(*p) for p in pts)+';')
def label(x,y,t,col='black',pos='center'):
 out.append(r'\node[anchor='+pos+',text='+col+'] at '+point(x,y)+' {'+t+'};')
def mark(x,y,i,filled=True):
 c=colors[i]
 p=point(x,y)
 path=[p+' circle (2.65pt)',point(x-2.5,y-2.5)+' rectangle '+point(x+2.5,y+2.5),point(x,y+3.45)+'--'+point(x-3.1,y-2.35)+'--'+point(x+3.1,y-2.35)+'--cycle'][i]
 out.append(r'\draw['+c+',fill='+(c if filled else 'white')+',line width=1pt] '+path+';')
begin(220)
rows=list(csv.DictReader(open('coefficients.csv')))
X=lambda n:44+42*n
Y=lambda y:30+(y+7)*18.5
label(3,210,r'\textbf{Magnitude} \quad $|c_{2n}|$','navy','west')
for e in [-7,-5,-3,-1,1]:
 line([(32,Y(e)),(310,Y(e))])
 label(26,Y(e),'$10^{%s}$'%e,'slate','east')
for n in range(7):
 label(X(n),17,'$%d$'%(6+2*n))
label(318,17,'$2n$','slate')
for i,c in enumerate(colors):
 pts=[(X(n)+4*(i-1),float(t['p_over_pi_plus_q'][1:].split()[0])) for n,t in enumerate(rows[i::3])]
 line([(x,Y(math.log10(abs(v)))) for x,v in pts],c+',line width=1.1pt'+['',',dashed',',densely dotted'][i])
 for x,v in pts:mark(x,Y(math.log10(abs(v))),i,v>0)
 mark(331,178-i*41,i)
 label(341,178-i*41,r'\textbf{'+labels[i]+'}',c,'west')
 label(341,163-i*41,'$'+['-637/5=-127.4','9079/40=226.975','-9149/10=-914.9'][i]+'$',c,'west')
label(326,210,r'\textbf{Leading ratio} \quad $c_8/c_6$','navy','west')
line([(325,63),(462,63)])
mark(331,48,0);label(341,48,'Positive coefficient','slate','west')
mark(331,31,0,False);label(341,31,'Negative coefficient','slate','west')
end('spectrum')
begin(216)
label(3,206,r'\textbf{Mass grid} \quad $\mu$','navy','west')
label(240,206,r'\textbf{Displacement in quoted half-widths}','navy','west')
X=lambda v:60+24*v
U=lambda v:303+53*v
for x in [0,2,4,6]:
 line([(X(x),46),(X(x),183)]);label(X(x),35,str(x),'slate')
line([(X(math.sqrt(12)),46),(X(math.sqrt(12)),183)],'slate,dashed')
for x in [-1,0,1,2]:
 line([(U(x),46),(U(x),183)]);label(U(x),35,'$%d$'%x,'slate')
fits=list(map(float,re.findall('tuned baseline in 1e-3 ([-.0-9]+)',Path('logs/regression.log').read_text())))
for i,k in enumerate(keys):
 f=fields[k]; y=165-49*i; color=colors[i]
 label(3,y,labels[i],color,'west')
 label(3,y-14,'%.3f'%f['relative_width_pct']+r'\%','slate','west')
 fit=json.load(open('certificates/fit-'+k+'.json'))['fits'][0]
 masses=fit['light_s']+f['stress'][0]['s']
 for s in masses:
  x=X(math.sqrt(s))
  line([(x,y-6),(x,y+6)],(color if s<12 else 'slate!60')+',line width=1.05pt')
 line([(U(-1),y),(U(1),y)],'slate!20,line width=15pt')
 b=f['reference']; h=[.001,.005,.05][i]
 for j,v in enumerate([f['baseline'],fits[i],f['all_rows']]):
  mark(U((v-b)/h),y+[4,-4,0][j],j,j!=1)
 if i==2:label(458,y+14,'$-0.014033$','slate','east')
for x,name,color in [(8,'Light masses','navy'),(102,'Heavy anchors','slate!60')]:
 line([(x,6),(x,16)],color+',line width=1.6pt')
 label(x+8,11,name,'slate','west')
for i,(x,name) in enumerate([(233,'Baseline'),(307,'Refit'),(363,'All angular rows')]):
 mark(x,11,i,i!=1);label(x+9,11,name,'slate','west')
end('matching')
begin(201)
label(3,190,r'\textbf{Photon} \quad Change after withholding $\mu=0$','navy','west')
X=lambda a:29+68*a
Y=lambda v:34+14*v
for p in [0,2,4,6,8]:
 line([(28,Y(p)),(266,Y(p))]);label(22,Y(p),str(p)+r'\%','slate','east')
for m in [0,1,2,3]:label(X(m),19,'$%d$'%m,'slate')
label(263,19,r'$\mu$')
pts=[(X(t['mu']),Y(t['pct_shift'])) for t in fields['p']['holdout']]
line(pts,'rust,line width=1.15pt')
for x,y in pts:mark(x,y,1)
label(X(1.7),169,r'$+8.45\%$ at $\mu=1.7$','rust')
line([(285,12),(285,193)])
label(300,190,r'\textbf{Light matter at zero mass}','navy','west')
for y,t in [(164,r'$\gamma+3\,\mathrm{Weyl}$'),(144,r'\large $-0.020252$'),(124,r'Conditional width $\pm 0.000065$')]:
 label(300,y,t,'navy','west')
line([(300,103),(463,103)])
label(300,84,r'\textbf{Spin two}','rust','west')
label(300,62,r'$-0.43(2)$ under a quartic law','rust','west')
label(300,40,'Uncertified extrapolation','slate','west')
label(300,22,r'An extra term shifts it by $45c$.','slate','west')
end('sensitivity')
