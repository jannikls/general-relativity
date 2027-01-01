if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
from math import sqrt,log10,ceil
import re,sys
base=Path(__file__).resolve().parent
def read(n):return (base/n).read_text().splitlines()
def start(name):
    global lines,fn
    fn=Path(name+'.tex')
    lines=[r'\begin{tikzpicture}[x=1cm,y=1cm,line cap=round,line join=round,font=\small]']
def put(s):lines.append(s)
def end():
    put(r'\end{tikzpicture}')
    fn.write_text('\n'.join(lines)+'\n')
def xy(x,y):return f'({x:.5f},{y:.5f})'
def label(x,y,s,color='black',style=''):
    put(r'\node['+color+','+style+'] at '+xy(x,y)+' {'+s+'};')
def draw(ps,sty):
    put(r'\draw['+sty+'] '+'--'.join(xy(*p) for p in ps)+';')
def frame(left,title,xt,yt,xlabel,wd=5.1):
    label(left-.06,4.7,title,'physnavy',r'anchor=west,font=\small\bfseries')
    for y,t in yt:
        draw([(left,y),(left+wd,y)],'slate!23,line width=.4pt')
        label(left-.06,y,'$'+t+'$','slate','anchor=east')
    for x,t in xt:
        draw([(left+x,-.08),(left+x,0)],'slate')
        label(left+x,-.29,'$'+t+'$','slate')
    draw([(left,4.28),(left,0),(left+wd,0)],'slate,line width=.65pt')
    label(left+wd/2,-.81,xlabel)
def trace(pts,col,k=0,line='solid',markers=True):
    if line:draw(pts,col+',line width=1.02pt,'+line)
    if not markers:return
    for x,y in pts:
        shape=['circle','rectangle','circle','rectangle','circle'][k]
        sty='fill='+('white' if k%3==1 or k==2 else col)+',draw='+col+',line width=.95pt,inner sep=0pt,minimum size=4pt,'+shape
        label(x,y,'',col,sty)
navy,red,gray='physnavy','clay','slate'
start('phase')
roots=[a.split() for a in read('flux/evidence/qrscan.log') if a.startswith('root ')]
val={(a[1],a[2]):int(a[3])/10**55 for a in map(str.split,read('flux/evidence/arm-arb.log')) if a[0]=='floor55'}
xt=[(i,str(i)) for i in range(6)]
frame(0,r'(a)  Spin at a zero, $\lambda$',xt,[(.7*i,'0.'+str(i+67)) for i in range(7)],r'Half-gap $10^3 d$')
for k,(name,col) in enumerate(zip(['pole','mean','equator'],[navy,gray,red])):
    f=lambda d:(val[name,'lambda']+val[name,'dlambda']*d-.67)*70
    trace([(0,f(0)),(5,f(.005))],col,k,['solid','dashed','solid'][k],False)
    trace([(float(r[1])*1000,70*(float(r[5])-.67)) for r in roots if r[2]==name and float(r[1])<=.005],col,k,None)
    label(5.03,f(.005),name,col,'anchor=west')
left=8.05
frame(left,r'(b)  Polar residual, $|\mathcal R_P|$',xt,[(i,str(i*25)) for i in range(5)],r'Half-gap $10^3 d$')
draw([(left,4),(left+5.1,4)],'clay,dashed,line width=.9pt')
env=[a.split() for a in read('flux/evidence/summary.log') if a.startswith('env ')]
for k,(a,col) in enumerate(zip(['0.85','0.915','0.98','1.025','1.07'],[gray,'slate!75!black',navy,'physnavy!75!clay',red])):
    pts=sorted((left+float(s[1])*1000,abs(float(s[5]))/25) for s in env if s[2]==a)
    trace(pts,col,k,['solid','dashed','solid','dashed','solid'][k])
    label(left+5.05,pts[-1][1],'$'+a+'$',col,'anchor=west')
label(left+5.53,4.22,r'$\alpha$',gray)
end()
start('barriers')
raw=read('tower/evidence/arm/box.log')
rows=[s for s in raw if s.startswith('real from')][:6]
vt=[s for s in raw if s.startswith('vertical from')][:15]
xt=[(.36+.92*i,str(m)) for i,m in enumerate([3,4,5,8,20,100])]
frame(0,r'(a)  Exterior loss $e$',xt,[(i*1.35,t) for i,t in enumerate(['0','0.05','0.10','0.15'])],r'Minimum $|m|$',5.35)
for (x,m),s in zip(xt,rows):
    y=27*float(s.split('bound [')[1].split()[0])
    draw([(x,0),(x,y)],'physnavy!60,line width=1.15pt')
    trace([(x,y)],navy,0,None)
    label(x,y+.24,f'{ceil(y/27*10000)/10000:.4f}'.lstrip('0'),navy,r'font=\footnotesize,fill=white,inner sep=.65pt')
left=7.65
xt=[(.4+i,str(m)) for i,m in enumerate([3,4,5,8,20])]
frame(left,r'(b)  Vertical phase ratio',xt,[(i,t) for i,t in enumerate(['0','0.25','0.50','0.75','1'])],r'Minimum $|m|$',4.85)
draw([(left,4),(left+4.85,4)],'clay,dashed,line width=.9pt')
for i,col in enumerate([gray,navy,red]):
    pts=[(x+left,4*float(s.split('ratio [')[1].split()[0])) for (x,m),s in zip(xt,vt[i::3])]
    trace(pts,col,i,['densely dotted','dashed','solid'][i])
    y=3.63-.48*(2-i)
    trace([(left+2.6,y),(left+3.1,y)],col,i,['densely dotted','dashed','solid'][i],False)
    trace([(left+2.85,y)],col,i,None)
    label(left+3.14,y,r'$\Omega='+['0.10','0.25','0.50'][i]+'$',col,'anchor=west')
end()
start('radius')
frame(0,r'(a)  Height in units of $r_-$',[(i*1.12,'0.'+str(i) if i else '0') for i in range(6)],[(i*.9,str(i/2) if i else '0') for i in range(5)],r'Charge $Q$',5.6)
pts=[]
for j in range(101):
    q=j/200
    d=sqrt(.64-q*q)
    pts.append((11.2*q,1.8*.55*d/(1-d)))
trace(pts,red,markers=False)
draw([(0,1.8),(5.6,1.8)],'dashed,slate,line width=.9pt')
trace([(0,.81),(5.6,.81)],navy,markers=False)
label(1.05,3.32,r'$0.55d/r_-$',red)
label(1,2.07,'disk edge',gray)
label(2.84,.49,'capped start',navy)
left=7.72
frame(left,r'(b)  Trace discrepancy $|D_\Gamma|$',[(i*.77,str(i+3)) for i in range(8)],[(4.02-i*.95,'10^{-'+str(i)+'}' if i else '1') for i in range(5)],'Angular cutoff $L$',5.55)
for k,(col,q) in enumerate([(navy,'0.5'),(red,'0.05')]):
    pts=[]
    for s in read('tower/evidence/arm/modes.log'):
        if s.startswith('result 512 '+str(k)+' '):
            l=int(s.split()[3])
            v=abs(float(s.split('[')[-1].split()[0]))
            pts.append((left+(l-3)*.77,4.02+.95*log10(v)))
    trace(pts,col,k,['solid','dashed'][k])
    label(left+[1.72,4.54][k],[1.68,3.9][k],'$Q='+q+'$',col)
end()
