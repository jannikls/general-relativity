"""Produce typeset table bodies and plot sources from the data in this release."""
from pathlib import Path
import math,csv,json
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
folder=Path('plates')
folder.mkdir(exist_ok=True)
def rows(n):return list(csv.DictReader(open(n+'.csv')))
ids='Cyg CygAlt CygShort GRS M33 M33low LMC MAXI NGC Ark Sgr DDlo DDhi M87 Fair OJ'.split()
labels='Cyg X-1|Cyg alt.|Cyg short|GRS|M33 X-7|M33 stress|LMC X-1|MAXI|NGC 1365|Ark 564|Sgr A*|M87* low|M87* high|M87* ref.|Fairall 9|OJ 287'.split('|')
def name(i):return labels[ids.index(i)]
def by(n,edge=None):
 return {(r['id'],int(r['m'])):r for r in rows('results/'+n) if not edge or r['edge']==edge}
cert=by('certified_intervals')
bands=by('bands')
edges=[by('edge_tests',s) for s in ('low','high')]
def sci(x,places=3,upper=None):
 x=D(x)
 n=x.adjusted()
 a=x.scaleb(-n)
 if upper!=None:a=a.quantize(D('1e-'+str(places)),rounding=ROUND_CEILING if upper else ROUND_FLOOR)
 return '$'+f'{a:.{places}f}'+r'\times10^{'+str(n)+'}$'
def table(file,records):
 (folder/(file+'.tex')).write_text('\n'.join(' & '.join(x)+r' \\' for x in records)+'\n')
t1=[];t2=[];t3=[];t4=[];t5=[]
for i in ids:
 for m in range(1,5):
  k=i,m
  b=bands[k]
  head=[name(i),str(m)]
  if k not in cert:
   t3.append(head+[b['test_alpha'],sci(b['test_wi']),sci(b['test_radius'],2),sci(b['wi_needed']),sci(str(D(b['test_wi'])/D(b['wi_needed'])),2)])
   continue
  c=cert[k]
  power=D(c['mu_lo_eV']).adjusted()
  a,z=[D(c['mu_'+end+'_eV']).scaleb(-power).quantize(D('1e-8'),rounding=how) for end,how in [('lo',ROUND_CEILING),('hi',ROUND_FLOOR)]]
  assert a<z
  margin=D(c['wi_floor'])/D(b['wi_needed'])
  t1.append(head+[str(a),str(z),'$'+str(power)+'$',c['tiles'],sci(c['wi_floor'],3,False),sci(b['wi_needed']),sci(str(margin),2)])
  t2.append(head+['$'+str(power)+'$']+[f"{D(b['CF_'+e+'_eV']).scaleb(-power):.5f}" for e in ('low','high')]+['$%+.2f$'%float(b[f+'_'+e+'_pct']) if b[f+'_'+e+'_pct'] else '---' for f in ('printed','half') for e in ('low','high')])
  t4.append(head+[c['alpha_lo'],c['alpha_hi'],sci(c['fa_no_collapse_GeV'],3,True),sci(c['fa_cycles_GeV'],3,True)])
  t5.append(head+[edges[j][k][side+'_alpha'] for j in (0,1) for side in (('slow','fast') if j==0 else ('fast','slow'))])
for x,y in zip(['energy','comparison','slow','collapse','brackets'],[t1,t2,t3,t4,t5]):table(x,y)
obs=sorted([r for r in rows('data/holdout') if int(r['primary'])+int(r['secondary'])],key=lambda r:float(r['delta_nats']))
table('influence',[[r['event'].replace('_',r'\_'),r['m1'],r['m2'],'both' if r['primary']=='1' else 'second',r['chi']]+[f"{float(r[z]):.4f}" for z in ['noise','sd_base','mean_alt','sd_alt']]+['$%+.5f$'%float(r['delta_nats'])] for r in obs])
print('tables',*[len(t) for t in (t1,t2,t3,t4,t5,obs)])
for key in ('primary','positive'):
 for flag in (0,1):
  p=[r for r in obs if (int(r['primary']) if key=='primary' else float(r['delta_nats'])>0)==flag]
  print(key,flag,len(p),sum(float(r['delta_nats']) for r in p))
def start(h):
 global out
 out=[r"""\documentclass{article}
\usepackage[T1]{fontenc}
\usepackage{mathpazo,tikz}
\usepackage[paperwidth=478pt,paperheight="""+str(h)+r"""pt,margin=0pt]{geometry}
\pagestyle{empty}
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\definecolor{navy}{RGB}{20,48,92}
\definecolor{rust}{RGB}{140,45,25}
\definecolor{slate}{RGB}{74,85,104}
\definecolor{grid}{RGB}{210,217,225}
\begin{document}
\null\begin{tikzpicture}[remember picture,overlay,shift={(current page.south west)},x=1pt,y=1pt,inner sep=0pt,outer sep=0pt,font=\small,text=navy,line cap=round,line join=round]
"""]
def end(n):
 out.append(r'\end{tikzpicture}\end{document}')
 (folder/(n+'.tex')).write_text('\n'.join(out))
def label(x,y,t,a='center',style=''):
 out.append(r'\node[anchor='+a+','+style+'] at (%.3f,%.3f) {'%(x,y)+t+'};')
def line(points,style='navy'):
 out.append(r'\draw[line width=0.9pt,'+style+'] '+' -- '.join('(%.3f,%.3f)'%p for p in points)+';')
def dot(x,y,c='navy',r=1.95):out.append(r'\fill['+c+'] (%.3f,%.3f) circle (%.2fpt);'%(x,y,r))
def rule(x,y,u,v,sty='grid,line width=.45pt'):line([(x,y),(u,v)],sty)
start(302)
for j,i in enumerate(ids[:13]):
 y=253-17*j
 label(4,y,name(i),'west')
 if j in (2,7):rule(4,y-8.5,474,y-8.5)
for m in range(1,5):
 x=77+102*(m-1)
 label(x+41,288,r'\textbf{'+str(m+1)+str(m)*2+'}')
 rule(x-4,274,x+89,274,'navy')
 for n in (0,3,6,9):
  X=x+9*n
  rule(X,40,X,265)
  label(X,30,str(n))
 for j,i in enumerate(ids[:13]):
  y=253-17*j
  if (i,m) in cert:
   v=math.log10(float(cert[i,m]['wi_floor'])/float(bands[i,m]['wi_needed']))
   col='rust' if v<1 else 'navy'
   rule(x,y,x+9*v,y,col+',line width=1.1pt')
   dot(x+9*v,y,col,2.4)
  else:rule(x+38,y,x+44,y,'slate')
label(269,9,r'$\log_{10}(\mathrm{growth\ floor}/\mathrm{required\ rate})$')
end('margins')
start(224)
for j,(i,power,wscale) in enumerate([('M33',-12,-10),('Ark',-17,-9)]):
 off=238*j
 x=off+39
 label(off+3,212,r'\textbf{('+('a' if not j else 'b')+') '+name(i)+' '+r'$\cdot$ 322}', 'west')
 band=bands[i,2]
 c=cert[i,2]
 left,right=[float(c['mu_'+e+'_eV'])*10**-power for e in ('lo','hi')]
 L,H=[float(band['CF_'+e+'_eV'])*10**-power for e in ('low','high')]
 U=lambda v:x+184*(v-L)/(H-L)
 rule(x,181,x+184,181,'slate,dashed')
 for u,a in ((x,'west'),(x+184,'east')):
  rule(u,178,u,184,'slate')
  label(u,193,'%.3f'%(L if u==x else H),a,'slate')
 rule(U(left),181,U(right),181,'rust,line width=4pt,line cap=butt')
 rule(U(left),177,x,144,'slate,line width=.55pt')
 rule(U(right),177,x+184,144,'slate,line width=.55pt')
 data=[]
 for tag in ('strip','tiles'):
  for l in open('logs/runA_'+tag+'.jsonl').readlines()[1:]:
   r=json.loads(l)
   if r['id']==i and r['m']==2 and r['bits']==512:data.append((float(r['alpha']),float(r['wi_floor'])*10**-wscale))
 data.sort()
 assert len(data)==101
 a,b=(2.049,2.054) if not j else (1.126,1.129)
 Y=lambda v:42+96*(v-a)/(b-a)
 print(i,'floor range',min(q for _,q in data),max(q for _,q in data))
 for n in range(round(1000*(b-a))+1):
  y=Y(a+n*.001)
  rule(x,y,x+184,y)
  label(x-5,y,'%.3f'%(a+n*.001),'east')
 X=lambda t:x+t*184/101
 line([(X(t+k),Y(q)) for t,(_,q) in enumerate(data) for k in (0,1)])
 for n,v in enumerate([left,(left+right)/2,right]):
  label(x+92*n,30,'%.4f'%v,['west','center','east'][n])
 label(x+92,11,r'$\mu\ (10^{'+str(power)+r'}\,\mathrm{eV})$')
 label(off+4,161,r'$\mathrm{floor}\ (10^{'+str(wscale)+'})$','west')
end('tiles')
start(225)
label(6,212,r'\textbf{(a) O4a}\quad Scan gain (nats)','west')
label(270,212,r'\textbf{(b) O4b}\quad Event gain (nats)','west')
for p in range(2):
 x=28+252*p
 width=209 if p==0 else 187
 X=lambda v:x+width*((v+13.6)/2.45 if not p else (v+.5)/27)
 Y=lambda v:40+133*((v+8)/12 if not p else (v+5)/6.5)
 for v in ([-8,-6,-4,-2,0,2,4] if not p else [-5,-4,-3,-2,-1,0,1]):
  rule(x,Y(v),x+width,Y(v),'slate' if not v else 'grid,line width=.45pt')
  label(x-5,Y(v),'$'+str(v)+'$','east')
 if p==0:
  for v in [-13.5,-13,-12.5,-12,-11.5]:label(X(v),27,'$'+str(v)+'$')
  label(x+width/2,9,r'$\log_{10}(\mu/\mathrm{eV})$')
  for j,(f,sty) in enumerate([('0.25','slate,densely dotted'),('0.5','navy,dashed'),('0.75','rust')]):
   points=[(X(math.log10(float(r['mu']))),Y(float(r['delta_nats']))) for r in rows('results/gw_scan') if r['contraction']==f]
   line(points,sty)
   if j==2:dot(*max(points,key=lambda q:q[1]),'rust',2.45)
   rule(x+70*j,191,x+70*j+18,191,sty)
   label(x+70*j+22,191,str(25*(j+1))+r'\%','west')
 else:
  for j,r in enumerate(obs):
   v=float(r['delta_nats'])
   col='navy' if v>0 else 'rust'
   rule(X(j),Y(0),X(j),Y(v),col+',line width=3pt,line cap=butt')
   dot(X(j),Y(v),col,1.5)
  for n in [1,5,10,15,20,25]:label(X(n-1),27,str(n))
  label(x+width/2,9,'Rank among affected events')
  label(x+13,Y(-4.52),'GW241011','west','rust')
  label(x+width-10,187,'GW240925','east')
end('prediction')
