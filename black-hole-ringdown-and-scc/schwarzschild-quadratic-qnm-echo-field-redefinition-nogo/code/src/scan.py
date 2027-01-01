"""Serial comparison evolutions. Run from a populated scratch directory."""
from pathlib import Path
import json, math, subprocess, sys
def simulate(**kw):
    subprocess.run([sys.executable,'-B','td.py',json.dumps(kw)],check=True)
for n in (10,20,40,6,3):
    e=10.**(-n)
    for m in ['rd','cr','gauss','dir','mix','off','high']:
        if m not in ('rd','cr') and n<10:continue
        if m=='off' and n!=20:continue
        for a in ([1.,.9,.7,.5,.3,.1] if m=='rd' else [-1] if m=='dir' else [0.] if m=='off' else [1.]):
            for b in ([-1,[0,1],0] if m=='mix' else [a]):
                tag='%s_%g_%g'%(m,e,a)
                if m=='mix':
                    tag='rd_1e-10_1_R4'+('i' if type(b)==list else 'm1' if b==-1 else 'z') if n==10 else tag+str(b)
                D=-4*(1+e+math.log(e))
                args=dict(eps=e,R2=a,R4=b,T=round((2*D+110) if m in ['rd','cr'] else D+108),tag=tag,mode='control' if m=='cr' else 'gr')
                if m=='high':args.update(dt=.02,h=2.5,outer=[0,.02,.05,.1,.17,.27,.4],every=10)
                if m!='gauss':args.update(data=dict(xt=0.,wt=1.5))
                simulate(**args)
for a,nm in [(-1,'m1'),([0,1],'i')]:
    simulate(tag='rd_1e-10_'+nm+'_R41',R2=a,R4=1,eps=1e-10,T=280,data=dict(xt=0.,wt=1.5))
