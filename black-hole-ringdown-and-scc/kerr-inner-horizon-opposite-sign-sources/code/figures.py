"""Generate the three figures from the delivered interval records."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import math,re
from decimal import Decimal as D
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':10,
    'pdf.fonttype':42,'axes.linewidth':.8,'xtick.major.width':.8,'ytick.major.width':.8,
    'xtick.direction':'out','ytick.direction':'out','axes.unicode_minus':True})
navy,red,gray,grid='#14305C','#8C2D19','#4A5568','#DFE4EA'
def setup(w,h):
    f,a=plt.subplots(figsize=(w,h))
    for k in ['top','right']: a.spines[k].set_visible(False)
    for k in ['bottom','left']: a.spines[k].set_color(gray)
    a.tick_params(colors=gray)
    a.set_axisbelow(True)
    return f,a
out=Path('figures')
out.mkdir(exist_ok=True)
def save(f,name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.025,
        metadata={'CreationDate':None,'ModDate':None,'Author':'Jannik Schilling','Creator':'Matplotlib'})
    plt.close(f)
def read(n):return Path('logs',n+'.log').read_text()
def balls(s):
    out=[]
    for t in re.findall(r'\[([^\]]+)\]',s):
        v,_,r=t.partition('+/-')
        x,e=D(v.strip() or '0'),D(r.strip() or '0')
        out.append((x-e,x+e))
    return out
def mid(r):return float((r[0]+r[1])/2)
data={}
for n in ('alternate','alt-left','alt-right','survey'):
    for row in read(n).splitlines():
        if row.startswith('RESULT '):
            data[D(row.split()[1])]=balls(row)
f,a=setup(3.35,2.4)
xs=['0.800','0.900','0.940','0.949','0.950','0.960','0.990']
for i,x in enumerate(xs):
    p,q,*_=data[D(x)]
    y=6-i
    a.plot([mid(q),mid(p)],[y,y],lw=1.15,color='#9CAABD')
    a.plot(mid(p),y,'o',ms=5,color=navy,label=r'$C_{\rm opt}$' if i==0 else '')
    a.plot(mid(q),y,'D',ms=4.4,color=red,label=r'$R$' if i==0 else '')
a.axvline(0,color=gray,lw=.85,ls='--')
a.set_xlim(-1.43,.88)
a.set_ylim(-.6,6.65)
a.set_yticks(range(7),xs[::-1])
a.set_ylabel(r'$a/M$')
a.set_xlabel('Polar coefficient')
a.set_xticks([-1.2,-.8,-.4,0,.4,.8])
a.tick_params(axis='x',labelsize=8.5)
a.legend(loc='lower left',frameon=False,ncol=1,handletextpad=.1)
save(f,'comparison')
f,a=setup(3.36,2.45)
soft=[(int(l.split()[1]),mid(balls(l)[0])) for l in read('alternate').split('SHIFT')[0].splitlines() if l.startswith('soft ')]
for sign,marker,c,lab in [(1,'o',navy,'Positive'),(-1,'v',red,'Negative')]:
    p=[(x,math.log10(abs(y))) for x,y in soft if sign*y>0]
    a.scatter(*zip(*p),s=21,marker=marker,color=c,label=lab,zorder=3)
a.axhline(math.log10(2.907e-17),color=gray,lw=.95,ls=(0,(4,2)))
a.text(20.3,-14.5,'Omitted sum bound',ha='right',color=gray,fontsize=9)
a.set(xticks=range(2,21,2),xlim=(1.35,20.65),ylim=(-54,4),xlabel=r'Angular degree $\ell$',ylabel=r'$\log_{10}|g E_v|$ at $p=0$')
a.grid(axis='y',color=grid,lw=.8)
a.legend(frameon=False,loc='lower left',handletextpad=.18)
save(f,'soft')
f,a=setup(6.6,2.36)
ref=D('.949211779505')
for n in ('fine','nodes-left','nodes-right','ties'):
    for row in read(n+'-linux-A').splitlines():
        if not row.startswith('FINAL 256 '):continue
        x,_,_,lo,hi=balls(row)
        s=(x[0]+x[1])/2
        t=(s-ref)*10**12
        if n=='ties':continue
        j=data[s]
        for delta,(l,h),color in [(-.98,(lo[0],hi[1]),gray),(.98,(j[-2][0],j[-1][1]),red)]:
            c=(l+h)*D('5e11')-D('7.265')*t
            a.errorbar(float(t)+delta,float(c),yerr=float((h-l)*D('5e11')),capsize=2,fmt='o',ms=2.4,color=color,lw=1)
a.axvspan(-45,45,color=navy,alpha=.055,lw=0)
a.set(xticks=[-84,-72,-60,-45,-27,-9,9,27,45,60,72,84],xlim=(-89,89),ylim=(-5.2,-3.23),
    xlabel=r'Scaled spin offset $t=10^{12}(a/M-0.949211779505)$',ylabel=r'$10^{12}R-7.265\,t$')
a.grid(axis='y',color=grid,lw=.8)
a.text(0,-3.39,'Primary bracket',color=navy,ha='center')
save(f,'nodes')
