"""Vector figures from the curvature intervals and characteristic signal."""
import os
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
os.environ.setdefault('MPLCONFIGDIR', str(Path('.plots').resolve()))
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Serif','mathtext.fontset':'dejavuserif',
 'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,
 'axes.edgecolor':'#394953','xtick.major.width':.6,'ytick.major.width':.6,
 'text.color':'#192e39','axes.labelcolor':'#192e39','xtick.color':'#192e39','ytick.color':'#192e39',
 'legend.frameon':False, 'legend.fontsize':10})
dark,accent='#005a77','#b54916'
def save(fig,name):
    fig.savefig(name+'.pdf',metadata={'CreationDate':None,'Creator':'Matplotlib','Author':'Jannik Schilling','Title':name.capitalize()})
x,a,b=np.loadtxt('reference/weyl.tsv',skiprows=1).T
fig,ax=plt.subplots(figsize=(6,2.58))
fig.subplots_adjust(left=.13,right=.975,bottom=.22,top=.955)
ax.axvspan(1,1.52,color='#eef2f4')
ax.axvline(1,lw=.8,ls='--',color='#566c76')
ax.text(1.05,485,'Past cone',fontsize=9)
for y,col,style,d in [(a,dark,'o-',0),(b,accent,'s--',4)]:
    ax.semilogy(x,(y+.5)*1e-10,style,color=col,mec='white',mew=.45,ms=4,lw=1.2,label=rf'$|\delta\Psi_{d}|$')
ax.set(xlim=(0,1.52),ylim=(.3,2600),xticks=[0,.25,.5,.75,1,1.25,1.5],xticklabels=['0','¼','½','¾','1','1¼','1½'],xlabel=r'Similarity radius $x$',ylabel='Curvature modulus')
ax.legend(loc='upper center',bbox_to_anchor=(.465,1.04),ncol=2,handlelength=2.3,columnspacing=1.3)
ax.yaxis.grid(True,lw=.45,color='#d1dce0')
ax.set_axisbelow(True)
save(fig,'curvature')
t,v=np.loadtxt('reference/evolution.dat').T
s=complex(*map(float,Path('polar/growth.seed').read_text().split()))
z=np.exp(s*t)
X=np.stack([z.real,z.imag],axis=1)
late=t>=28
c=np.linalg.lstsq(X[late],v[late],rcond=None)[0]
env=abs(z)*np.linalg.norm(c)
print('Late relative error',np.linalg.norm((X[:,0]*c[0]+X[:,1]*c[1]-v)[late])/np.linalg.norm(v[late]))
fig,(ax,ex)=plt.subplots(2,1,figsize=(6,3.15),sharex=True,gridspec_kw={'height_ratios':[1.55,1]})
fig.subplots_adjust(left=.137,right=.975,bottom=.17,top=.968,hspace=.17)
for p in (ax,ex):
    p.axvspan(28,48,color='#eef2f4')
    p.axhline(0,color='#bccbd2',lw=.6)
    p.set_xlim(0,48)
ax.plot(t,v/1000,lw=1.05,color=dark)
for sign in [1,-1]:ax.plot(t,sign*env/1000,lw=1,ls=(0,(4,2)),color=accent)
ax.set(ylabel=r'$10^{-3}p_1$',ylim=(-3.85,3.85),yticks=[-3,0,3])
ax.text(1.3,2.45,'Cone signal',color=dark,fontsize=9)
ax.text(13,2.45,'Mode envelope',color=accent,fontsize=9)
ex.plot(t,v/env,color=dark,lw=.9)
ex.set(ylabel=r'$p_1 / \mathcal{A}$',xticks=np.arange(0,49,4),xlabel=r'Elapsed similarity time $\Delta\tau$',yticks=[-1,0,1])
save(fig,'pulse')
