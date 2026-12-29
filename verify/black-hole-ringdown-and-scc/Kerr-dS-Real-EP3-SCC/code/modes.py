"""Finite witness certificates. Seeds here are decimal strings, labels are heuristic."""
if not __debug__: raise RuntimeError("no optimization")
from certify import *
import csv
from fractions import Fraction
fixed={'D':('.3','6','.7'),'N':('.95','3','.7')}
groups={
'E':[
 ('dS',0,0,'0.353789289','0','0.007349316','0'),
 ('PS',1,0,'0.48280185','2.07498067','2.03909444','-0.002702'),
 ('PS',1,1,'0.29501122','6.53446','1.4687529','0.025401'),
 ('PS',2,2,'0.285657','12.697908','3.859663','0.0485365')],
'D':[
 ('dS',0,0,'.292537','0','.001265','0'),
 ('dS',1,0,'1.602575','0','2.001295','0'),
 ('dS',1,1,'1.603197','.1001394','1.99848','.197948'),
 ('dS',1,-1,'1.603197','-.1001394','1.99848','-.197948'),
 ('PS',1,0,'1.114425','3.786026','2.025113','-.012817'),
 ('PS',1,1,'.99160749','5.411712','1.433398','.090381'),
 ('PS',1,-1,'1.204362','2.750863','2.37867','-.169618'),
 ('PS',2,-2,'1.173306','4.362947','7.201414','-.324687')],
'N':[
 ('NE',0,0,'.11221682533','0','.00958871','0'),
 ('NE',1,1,'.05613174','5.81468869','1.341822','.00592'),
 ('NE',2,2,'.05055415','11.51816','3.338055','.010344'),
 ('NE',2,-2,'.05055415','-11.51816','3.338055','-.010344'),
 ('NE1',2,2,'.15166058','11.518124','3.337955','.031032')]
}
def witness(x,c,b,l,m,X,extra=0):
    ctx.cap=2
    def system(v,N):
        s,L=v
        def col(j):
            return evaluate(S([s,1-j]),S([L,j]),S([x]),c,S([b]),R(1),N,m,(l-abs(m))%2,False)
        a,d=col(0),col(1)
        return Mat([[z[0]] for z in a]),Mat([[z[1],w[1]] for z,w in zip(a,d)])
    for N in [140,190,230,260]:
        F,A=system(X,N+extra)
        dx=A.solve(F)
        X=[(v-dx[i,0]).mid() for i,v in enumerate(X)]
    box,D,_=inclusion(X,lambda v:system(v,310+extra),R('1e-26') if not extra else R('1e-40'),False)
    assert D[1,1].abs_lower()>0
    return box
def run():
    assert {k:len(v) for k,v in groups.items()}==dict(E=4,D=8,N=5)
    for rows in groups.values():
        assert len({(Fraction(u),Fraction(v)) for _,_,_,u,v,_,_ in rows})==len(rows)
    ep=prove(R(1))
    checked_m2=False
    with open('modes.csv','w') as stream:
        w=csv.writer(stream)
        w.writerow('case x c b label ell_seed m Re_s Im_s Re_L Im_L a Lambda mu Re_Mw Im_Mw beta_mode'.split())
        for key,(x,c,b) in dict(E=(ep[2].real,R(2),ep[3].real),**{k:tuple(map(R,v)) for k,v in fixed.items()}).items():
            roots=[]
            below=False
            for label,l,m,u,v,p,q in groups[key]:
                print(key,label,l,m,flush=True)
                s,L=witness(x,c,b,l,m,[C(u,v),C(p,q)])
                assert all(not s.overlaps(y) for y in roots)
                roots.append(s)
                a,_,la,mu,om,beta=physical(x,c,b,R(1),s)
                print('omega*M',om.str(13),'beta',beta.str(13))
                assert beta>0 and (beta<half or beta>half)
                if key=='E' and m==2:
                    assert beta<R('0.263739')
                    checked_m2=True
                below|=beta<half
                fmt=lambda z:z.mid().str(17,radius=False)
                w.writerow([key,*map(fmt,[x,c,b]),label,l,m,*map(fmt,[s.real,s.imag,L.real,L.imag,a,la,mu,om.real,om.imag,beta])])
            assert below
        assert checked_m2
if __name__=="__main__":run()
