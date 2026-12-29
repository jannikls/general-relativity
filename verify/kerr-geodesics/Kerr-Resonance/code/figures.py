"""Vector artwork from a successful run. Argument is the output directory."""
if not __debug__: raise RuntimeError("Run without -O")
import csv, re, sys
from pathlib import Path
from fractions import Fraction
import matplotlib as mpl
mpl.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
out=Path(sys.argv[1] if len(sys.argv)>1 else 'figures')
out.mkdir(exist_ok=True,parents=True)
log=Path("logs/verification.log").read_text()
assert log.endswith('All checks passed.\n')
def rows(name):
    with open('logs/'+name+'.csv') as stream:return list(csv.DictReader(stream))
ink,blue,rust='#202b35','#005d77','#b04317'
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'serif','font.serif':['STIXGeneral'],
    'mathtext.fontset':'stix','font.size':10.5,'axes.labelsize':11.5,'axes.linewidth':.65,
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':ink,
    'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,
    'xtick.major.size':3,'ytick.major.size':3,'path.simplify':False})
def finish(fig,name):
    for ax in fig.axes:
        ax.grid(axis='y',color='#d9dfe1',lw=.45)
        ax.set_axisbelow(True)
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
fig,ax=plt.subplots(figsize=(6,2.4))
fig.subplots_adjust(left=.113,bottom=.206,right=.982,top=.964)
data=rows('curve')
assert len(data)==331
x=[float(Fraction(t['Q'])) for t in data]
y=[(int(t['lower_nu_1e12'])+int(t['upper_nu_1e12'])-800000000000)/2e6 for t in data]
ax.plot(x,y,color=blue,lw=1.6)
ax.axhline(0,color=ink,lw=.75,ls=(0,(4,3)))
probes=[int(i) for i in re.findall(r'Q times 10\^16 (\d+)',log)]
assert len(probes)==6
for j,(l,h) in enumerate(zip(probes[::2],probes[1::2]),1):
    q=(l+h)/2e16
    ax.plot(q,0,'o',mec='white',mew=.7,mfc=rust,ms=6,zorder=4)
    ax.annotate('$Q_'+str(j)+'$',(q,0),xytext=((-4 if j!=2 else 4),9),
                textcoords='offset points',ha=('right' if j!=2 else 'left'),color=rust)
ax.set(xlim=(0,.174),ylim=(-7.65,6.45),xlabel=r'Carter constant $Q$',
       ylabel=r'$10^6\,(\nu-2/5)$',yticks=range(-6,7,2),xticks=[k/100 for k in range(0,17,2)])
finish(fig,'rotation')
fig,axes=plt.subplots(1,2,figsize=(6,2.72))
fig.subplots_adjust(left=.106,right=.977,top=.833,bottom=.182,wspace=.31)
data=rows('paths')
target=list(map(float,re.search('rounded target (.*) error',log)[1].split()))
for ax,col,ylabel in zip(axes,('a','Q'),('Spin $a$','Carter constant $Q$')):
    for path,color,style,name in [('fixed',blue,'-',r'$\nu=2/5$'),('bridge',rust,(0,(3,1.5)),'Variable ratio')]:
        pts=[(float(t['E']),float(t[col])) for t in data if t['path']==path]
        assert len(pts)==65
        ax.plot(*zip(*pts),ls=style,lw=1.55,color=color,label=name)
        for e,v in (pts[:1] if path=='bridge' else [pts[0],pts[-1]]):
            ax.plot(e,v,'o',mfc='white',mec=color,ms=5,mew=1.15,zorder=4)
    ax.plot(target[1],target[0 if col=='a' else 3],'D',mfc=ink,mec='white',mew=.65,ms=5.5,label='Common cusp',zorder=5)
    ax.set(xlabel=r'Specific energy $E$',xlim=(.73,1.015),xticks=[.75,.8,.85,.9,.95,1])
    ax.set_title(ylabel,loc='left',pad=2,fontsize=11)
axes[0].set(ylim=(.99658,.99862),yticks=[.997,.9975,.998,.9985])
axes[0].yaxis.set_major_formatter(FormatStrFormatter('%.4f'))
axes[1].set(ylim=(-.009,.238),yticks=[0,.05,.1,.15,.2])
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=3,bbox_to_anchor=(.535,1.037))
finish(fig,'cusps')
