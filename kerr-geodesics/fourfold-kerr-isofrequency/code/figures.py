"""Vector artwork. Run in code/ after run_verify.sh. Uses Matplotlib only."""
import csv
import matplotlib as mpl
mpl.use('pdf')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from matplotlib.ticker import FormatStrFormatter
mpl.rcParams.update({
    'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'dejavusans',
    'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,
    'axes.labelsize':10,'xtick.labelsize':8,'ytick.labelsize':8,
    'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,
    'axes.edgecolor':'#53677a','text.color':'#14283c','axes.labelcolor':'#14283c',
    'xtick.color':'#283849','ytick.color':'#283849','path.simplify':False})
blue,red,navy,gray='#006789','#b74710','#152f49','#8293a2'
def data(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
trace=data('trace')
orb=data('orbits')
def series(seq,k):return [float(r[k]) for r in seq]
e,res=series(trace,'e'),series(trace,'phi_residual')
ecc,en=series(orb,'e'),series(orb,'E')
assert len(orb)==4 and sum(a*b<0 for a,b in zip(res,res[1:]))==4
def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d8e0e6',lw=.5)
def label(ax,i,x,y,offset):
    ax.plot(x,y,'o',ms=5.8,color=red,mec='white',mew=.7,zorder=6)
    ax.annotate(str(i),(x,y),xytext=offset,textcoords='offset points',
                color=red,ha='center',va='center',weight='bold',zorder=8)
def save(fig,name):
    fig.savefig(name+'.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
fig=plt.figure(figsize=(6.45,3.54))
ax=fig.add_axes([.115,.145,.86,.805])
grid(ax)
ax.set(xlim=(0,.56),ylim=(-7.1,5.25),xlabel=r'Eccentricity $e$',
       ylabel=r'$10^{4}\,(\Omega_{\phi}-\Omega_{\phi *})$',yticks=[-6,-4,-2,0,2,4])
ax.axhline(0,color=gray,lw=.8,ls='--')
ax.plot(e,[r*1e4 for r in res],lw=1.6,color=blue)
ax.add_patch(Rectangle((.036,-.32),.041,.64,ec=navy,fc='#cae3ee',alpha=.7,lw=.75,zorder=3))
ax.text(.056,.64,'1–3',ha='center',color=red,weight='bold')
for x in ecc[:3]:ax.plot(x,0,'o',ms=3.6,color=red,mec='white',mew=.4,zorder=4)
label(ax,4,ecc[-1],0,(10,6))
z=fig.add_axes([.233,.257,.45,.276],facecolor='white')
for x,y in [(.036,.038),(.077,.074)]:
    fig.add_artist(ConnectionPatch((x,-.32),(y,4.0),'data','data',axesA=ax,axesB=z,
                                   lw=.65,color=gray,ls='dotted',zorder=.5))
grid(z)
z.set(xlim=(.038,.074),ylim=(-1.6,4.0),xticks=[.04,.05,.06,.07],yticks=[-1,0,1,2,3,4])
z.set_ylabel(r'$10^{7}\,\Delta\Omega_\phi$',fontsize=8,labelpad=2)
z.tick_params(labelsize=7.6,pad=2)
z.plot(e,[r*1e7 for r in res],lw=1.3,color=blue)
z.axhline(0,color=gray,lw=.7,ls='--')
for i,(x,off) in enumerate(zip(ecc,[(6,-10),(1,11),(-3,11)]),1):
    label(z,i,x,0,off)
save(fig,'crossings')

fig=plt.figure(figsize=(6.45,2.77))
ax=fig.add_axes([.11,.19,.38,.72])
grid(ax)
ax.set(xlim=(0,.55),ylim=(.776,.868),xticks=[0,.1,.2,.3,.4,.5],
       yticks=[.78,.80,.82,.84,.86],xlabel=r'Eccentricity $e$',ylabel=r'Specific energy $E$')
for x,y in zip(ecc[:3],en[:3]):ax.plot(x,y,'o',ms=3.6,color=red,mew=.35,mec='white')
label(ax,4,ecc[-1],en[-1],(-11,1))
ax.add_patch(Rectangle((.023,.778),.065,.011,ec=gray,fc='none',lw=.7))
ax.text(.105,.783,'1–3',fontsize=8,color=red,weight='bold',va='center')
z=fig.add_axes([.197,.579,.184,.259],facecolor='white')
grid(z)
z.set(xlim=(.035,.076),ylim=(.7808,.7862),xticks=[.04,.07],yticks=[.782,.785])
z.tick_params(labelsize=7,pad=1)
for i,(x,y) in enumerate(zip(ecc[:3],en[:3]),1):label(z,i,x,y,(0,9) if i<3 else (0,-10))
ax=fig.add_axes([.615,.19,.36,.72])
ax.set(xlim=(1,4.1),ylim=(4.55,.45),xticks=[1,2,3,4],yticks=[1,2,3,4],
       xlabel=r'Boyer–Lindquist radius $r$',ylabel='Orbit')
ax.tick_params(axis='y',length=0,labelcolor=red)
ax.grid(axis='x',color='#d8e0e6',lw=.5)
ax.set_axisbelow(True)
for i,(lo,hi) in enumerate(zip(series(orb,'rp'),series(orb,'ra')),1):
    ax.plot([lo,hi],[i,i],lw=2.3,color=blue)
    ax.plot(lo,i,'o',ms=4.5,mec=navy,mew=1,mfc='white')
    ax.plot(hi,i,'o',ms=4.5,color=navy)
ax.text(1.11,.53,'Pericenter to apocenter',fontsize=8,ha='left')
save(fig,'elements')
