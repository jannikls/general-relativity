"""Display only. Run at the archive root after the verification."""
import csv, hashlib, math
from pathlib import Path
import matplotlib as mpl
mpl.use('pdf')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
mpl.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Serif',
    'font.size':9,'mathtext.fontset':'stix','axes.linewidth':.6,
    'axes.edgecolor':'#405466','text.color':'#122636',
    'xtick.color':'#213949','ytick.color':'#213949',
    'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.labelsize':11})
src=Path('charts.csv')
assert hashlib.sha256(src.read_bytes()).hexdigest()+'  charts.csv' in Path('SHA256SUMS').read_text().splitlines()
def mid(t):return float(t.strip('[]').split()[0])
D={}
for r in csv.DictReader(src.open()):
    d={k:mid(r[k]) for k in ('bc','h','x_re','x_im','ex')}
    D.setdefault((int(r['m']),int(r['n'])),[]).append(d)
assert len(D)==12 and sum(map(len,D.values()))==330
B=math.sqrt(19999)/10000
Path('figures').mkdir(exist_ok=True)
for m in [2,1]:
    fig=plt.figure(figsize=(6.55,3.54))
    zlist=[0,1,2,3,4,6,7] if m==2 else [2,3]
    dl=[(5,.70730,.70750)] if m==2 else [(1,.11855,.11880),(0,.03820,.03840)]
    colors=['#343578','#305290','#2368a0','#0d798b','#007e70','#24704a','#506128'] if m==2 else ['#343578','#007e70']
    def axis(x,y,w,h,ticks=True):
        ax=fig.add_axes([x,y,w,h])
        ax.set_xlim(1,0)
        ax.set_xticks([1,.75,.5,.25,0],['1','0.75','0.5','0.25','0'])
        ax.grid(True,lw=.42,color='#ced9df')
        ax.set_axisbelow(True)
        if ticks:ax.set_xlabel(r'$b/b_0$',labelpad=1)
        else:ax.tick_params(axis='x',labelbottom=False)
        return ax
    for i,(n,lo,hi) in enumerate(dl):
        h=.30/len(dl)
        a=axis(.14,.93-(i+1)*h,.78,h-.047,False)
        a.set_ylim(lo,hi)
        a.set_yticks([lo,hi],[f'{lo:.5f}',f'{hi:.5f}'])
        for r in D[m,n]:
            b,t,v,e=r['bc']/B,r['h']/B,-r['x_im'],r['ex']
            a.add_patch(Rectangle((b-t,v-e),2*t,2*e,fc='#f9d6ba',ec='#ab491d',lw=.65))
        a.text(1.015,.5,'$n='+str(n)+'$',transform=a.transAxes,color='#983709',va='center',fontsize=10)
    fig.text(.14,.96,r'(a)  Finite damping  $-\mathrm{Im}\,w$',va='center')
    fig.text(.92,.96,'$m='+str(m)+'$',ha='right',va='center',fontsize=11)
    left=axis(.105,.142,.345,.36)
    right=axis(.591,.142,.345,.36)
    for ax,top,ticks in [(left,50 if m==2 else 26,[0,10,20,30,40,50] if m==2 else [0,5,10,15,20,25]),(right,.14 if m==2 else .08,[0,.04,.08,.12] if m==2 else [0,.02,.04,.06,.08])]:
        ax.set_ylim(0,top)
        ax.set_yticks(ticks)
        ax.tick_params(axis="y",pad=16) 
    fig.text(.105,.55,r'(b)  Zero damping  $-10^3\,\mathrm{Im}\,w$',va='center')
    fig.text(.591,.55,r'(c)  Upper bound on $|P-P_0|$',va='center')
    for j,n in enumerate(zlist):
        color=colors[j]
        data=D[m,n]
        p0=complex(2.050928966177988,j+.5) if m==2 else complex(0,1.919070585858468+j+.5)
        x=[r['bc']/B for r in data]
        y=[500*r['bc']*r['x_im'] for r in data]
        bounds=[abs(complex(r['x_re'],r['x_im'])-p0)+r['ex'] for r in data]
        left.plot(x,y,color=color,lw=1.3,solid_capstyle='round')
        right.stairs(bounds,[0]+[(k+.5)/34 for k in range(34)]+[1],baseline=None,color=color,lw=1.05)
        for ax,v in [(left,y[-1]),(right,bounds[-1])]:
            ax.text(1.026,v,f'{n}',color=color,ha='right',va='center',fontsize=8)
    fig.savefig(f'figures/m{m}_extremal_bifurcation.pdf', metadata={'CreationDate':None,'Creator':'Matplotlib','Author':'Jannik Schilling'})
