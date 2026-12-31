# certified lower bound of N(a,1) on a-cells: gain of the sector-A ground state minus every other possible loss. usage sweep.py threads a0n a0d a1n a1d [a0n ...]
import sys, subprocess, glob, bisect
sys.path.insert(0,'.')
import loss
from loss import *
from tailc import tail
from fractions import Fraction as Fr
AT=sorted([float(x) for x in l.split()] for f in glob.glob('ang?.txt')+glob.glob('angx?.txt') for l in open(f));AS=[r[0] for r in AT]
CM=AT[-1][1];qa,qb,qg,_=tail(CM*(1-1e-9))
for r,s in zip(AT,AT[1:]): assert s[0]<=r[1]*(1+1e-12)
def ground(c0,c1):
    i=max(0,bisect.bisect_right(AS,c0)-1);lo_,hi_,g=99.,-99.,99.
    assert c0>=AS[0]
    while i<len(AT) and AT[i][0]<=c1: lo_=min(lo_,AT[i][2]);hi_=max(hi_,AT[i][3]);g=min(g,AT[i][4]);i+=1
    if c1>=CM: lo_=min(lo_,float(qa)-1e-9);hi_=max(hi_,float(qb)+1e-9);g=min(g,float(qg)-1e-9)
    return lo_,hi_,g
def grid(a1):
    g=[Fr(3,10)] if a1<Fr(1,5) else [Fr(8,25)]
    while g[-1]<Fr(11,5): g.append(g[-1]+(Fr(1,50) if g[-1]<Fr(3,5) else Fr(1,40) if g[-1]<Fr(3,2) else Fr(1,25)))
    return g
def run(cells,nt):
    rows=[];meta=[]
    for a0,a1 in cells:
        g=grid(a1)
        for u0,u1 in zip(g,g[1:]):
            c0=float(u0/a1)*(1-1e-12);c1=float(u1/a0)*(1+1e-12) if a0>0 else 1e300
            ql,qh,gg=ground(c0,c1);rows.append('%d %d %d %d %d %d %d %d %d %d'%(a0.numerator,a0.denominator,a1.numerator,a1.denominator,u0.numerator,u0.denominator,u1.numerator,u1.denominator,int(ql*1e4)-1,int(qh*1e4)+2));meta.append(gg)
    out=subprocess.run(['./gain','256',str(nt)],input='\n'.join(rows)+'\n',capture_output=True,text=True).stdout.split('\n');n=0;res=[]
    for a0,a1 in cells:
        g=grid(a1);A0,A1=arb(a0.numerator)/a0.denominator,arb(a1.numerator)/a1.denominator;f=lambda x:arb(x.numerator)/x.denominator
        prelo=lo((1+A0*A0)**(arb(3)/2)/(2*PI*PI*(1-A0*A0).sqrt()));prehi=hi((1+A1*A1)**(arb(3)/2)/(2*PI*PI*(1-A1*A1).sqrt()))
        G=arb(0);LA=arb(0);LB=arb(0);used=0
        for u0,u1 in zip(g,g[1:]):
            w=out[n].split();gg=meta[n];n+=1;U0,U1=f(u0),f(u1);du=U1-U0;ok=w[0]!='fail' and float(w[0])>0
            if ok: G+=U0*du*arb(gg)*arb(float(w[0])*(1-1e-10));used+=1
            LA+=cellA(A0,A1,U0,U1,ok)*du;LB+=cell(A0,A1,U0,U1,'B',EB)[0]*du
        us=arb('.02')
        for s in 'AB':
            v=lowQ(A0,A1,us,s)
            if not A0>0 or us/(A0*A0)>1:
                w_,_=cell(A0,A1,arb(0),us,s,EB,1.);v=w_ if v<w_ else v
            if s=='A': LA+=v*us
            else: LB+=v*us
        def rng(x,y,r):
            nonlocal LA,LB
            m=max(1,int(math.log(float(y/x))/math.log(r)+.999));q=(y/x)**(arb(1)/m)
            for k in range(m):
                z=(x*q).mid() if k<m-1 else y;LA+=cellA(A0,A1,x,z,False)*(z-x);LB+=cell(A0,A1,x,z,'B',EB)[0]*(z-x);x=z
        rng(us,f(g[0]),1.1);rng(f(g[-1]),arb(30),1.2)
        FU=far_u(A0,A1,'A',30)+far_u(A0,A1,'B',30)
        Gl=lo(G*prelo);La=hi(LA*prehi);Lb=hi(LB*prehi);N=lo(Gl-La-Lb-FU*prehi)
        res.append(N);print('%s %s gain %.6f lossA %.6f lossB %.6f far %.1e used %d/%d Nlow %.6f %s'%(a0,a1,float(Gl),float(La),float(Lb),float(FU),used,len(g)-1,float(N)-1e-6,'OK' if N>arb('.000001') else 'FAIL'),flush=True)
    return res
import math
if __name__=='__main__':
    nt=int(sys.argv[1]);v=[Fr(x) for x in sys.argv[2:]];run(list(zip(v,v[1:])),nt)
