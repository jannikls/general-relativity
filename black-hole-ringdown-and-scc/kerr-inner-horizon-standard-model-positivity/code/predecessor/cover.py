if not __debug__: raise SystemExit("Assertions required")
"""Exact rational ledger. Check the external digest before use."""
from fractions import Fraction as Q
import csv,io,json,sys
from pathlib import Path
P,Qcap="ordinary","endpoint"
def spin(n):return Q(2000*n,10**6+n*n)
def build(parent):
    rows=[]
    source=json.loads((parent/P/'data/ledger.json').read_text())
    assert len(source)==270
    for v in reversed(source):
        assert len(v)==20 and all(type(t)==int and t>=0 for t in v)
        i,j,F,D,H,R,T,G,f,g,*rest=v
        p,w=sum(rest[:4]),sum(rest[4:8])
        assert F-G==f-g==D+H+R+T
        assert rest[8:]==[g-p-w,g-p-3*w]
        rows.append([len(rows)+1,'ordinary',i,j,str(spin(j)),str(spin(i)),1,g,0,0,g,p,w,0,0,*rest[8:]])
    cap=list(csv.DictReader((parent/Qcap/'data/cover.csv').open()))[0:]
    assert len(cap)==4
    for v in cap:
        i,j=int(v['rho_lo_milli']),int(v['rho_hi_milli'])
        assert v['source']=='Endpoint' and str(spin(j))==v['spin_lo'] and str(spin(i))==v['spin_hi']
        k=Q(j*j-10**6,4*10**6)
        g,G,N,X=[int(v[a]) for a in ('ordinary_micro','total_micro','scaled_credit_nano','credit_micro')]
        bonus=lambda n:int(Q(n,1000)/k**2)
        assert X==bonus(N) and G==g+X
        Y=bonus(3103)
        rows.append([len(rows)+1,'cap',i,j,str(spin(j)),str(spin(i)),int(v['right_closed']),g,N,X,G,
                     1555,565,3103,Y,G+Y-2120,G+Y-3250])
    check(rows)
    return rows
def check(rows):
    assert len(rows)==274
    prev=Q(18700,37469)
    for k,row in enumerate(rows,1):
        a,b,i,j,l,h,c,g,n,x,G,p,w,m,y,t,u=row
        assert a==k and b==('ordinary' if k<=270 else 'cap')
        assert j==3750-10*k and i+10==j
        assert prev==Q(l)==spin(j)<Q(h)==spin(i)
        assert c==int(i!=1000)
        if k==271:assert Q(l)==Q(1300,1301)
        assert g+x==G and t==G+y-p-w and u==G+y-p-3*w
        assert min(p,w,n,x,m,y)>=0 and t>=10339 and u>=9387
        if k>270:
            assert t>=331371 and u>=330241 and n+m>=111411 and y-p>=5901
            assert g-p-w>=7572 and g-p-3*w>=6442
            assert (p,w,m)==(1555,565,3103)
            for charge,gain in ((x,n),(y,m)):
                assert charge*(j*j-10**6)**2<=16*10**9*gain<(charge+1)*(j*j-10**6)**2
        else:assert m==n==x==y==0
        prev=Q(h)
    assert prev==1
    assert min(r[-2] for r in rows)==10339 and min(r[-1] for r in rows)==9387
def render(parent):
    s=io.StringIO()
    out=csv.writer(s,lineterminator='\n')
    out.writerow('row source rho_lo_milli rho_hi_milli spin_lo spin_hi right_closed G_base_micro G_band_nano G_credit_micro G_micro P_loss_micro W_loss_micro P_band_nano P_credit_micro C1_micro C3_micro'.split())
    out.writerows(build(parent))
    return s.getvalue()
if __name__=='__main__':print(render(Path(sys.argv[1])),end='')
