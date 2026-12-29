"""Generate manuscript figures from the two verified tables."""
from pathlib import Path
import csv
from decimal import Decimal as D
import matplotlib as mpl
mpl.use('pdf')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix',
 'font.size':10,'axes.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#394858','axes.linewidth':.65,'xtick.major.width':.6,'ytick.major.width':.6,
 'pdf.fonttype':42,'path.simplify':False})
out=Path('figures')
out.mkdir(exist_ok=True)
def canvas():
    fig,ax=plt.subplots(figsize=(5.65,2.52))
    fig.subplots_adjust(left=.105,right=.975,bottom=.22,top=.96)
    ax.grid(axis='y',color='#dce2e7',linewidth=.55)
    ax.set_axisbelow(True)
    return fig,ax
def save(fig,name):
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
blue,red,green='#164671','#ad421d','#007463'
fig,ax=canvas()
with open('spectrum.csv') as src: data=list(csv.DictReader(src))
for l,col,mark in zip((2,3,4),(blue,red,green),('o','s','^')):
    rows=[row for row in data if int(row['ell'])==l]
    x=[1/int(r['denominator']) for r in rows]
    y=[float((D(r['lower'])+D(r['upper']))*int(r['denominator'])/2) for r in rows]
    ax.axhline(4/(l*(l+1)),color=col,ls=(0,(4,3)),lw=.8)
    ax.plot(x,y,color=col,marker=mark,lw=1,ms=4,label=rf'$\ell={l}$')
ax.set_xscale('log',base=2)
ax.set_xticks([2**(-i) for i in range(14,1,-2)],[rf'$2^{{-{i}}}$' for i in range(14,1,-2)])
ax.set_xlim(2**-14.4,2**-1.6)
ax.set_ylim(0,.71)
ax.set_yticks([0,.2,.4,.6])
ax.set(xlabel=r'$q=k^2$',ylabel=r'$\lambda/q$')
ax.legend(frameon=False,ncol=3,loc='center left',bbox_to_anchor=(0,.7),handlelength=1.5)
save(fig,'small_k_scaling')
fig,ax=canvas()
with open('profile.csv') as src:
    reader=csv.reader(src)
    next(reader)
    z,a,b=zip(*([D(s.strip('[]').split()[0]) for s in row] for row in reader))
x=[float(-(1-r).log10()) for r in z]
for i,y,col,style in [(0,a,blue,'-'),(4,b,red,'--')]:
    ax.plot(x,list(map(float,y)),style,color=col,lw=1.45,label=rf'$|\mathcal{{W}}_{i}|$')
ax.set_yscale('log')
ax.set(xlim=(0,10.45),ylim=(.1,350),xlabel=r'$-\log_{10}(1-z)$',ylabel='Radial magnitude')
ax.legend(frameon=False,loc='upper left',ncol=2)
save(fig,'weyl_curvature_profile')
