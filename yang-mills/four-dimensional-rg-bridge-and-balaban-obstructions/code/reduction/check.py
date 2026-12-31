"""Exact small determinants, drift and independent Laurent checks."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import re,sys,os
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
from cert.recheck import check
def ball(s,key):
    m=re.fullmatch(key+r'=\[(-?\d+),(-?\d+)\]e-42',s)
    assert m,s
    a,b=map(int,m.groups())
    assert b==a+1
    return D(a).scaleb(-42),D(b).scaleb(-42)

def assess(lines):
    ctx=getcontext()
    ctx.prec=96
    ctx.Emax=999999999
    ctx.Emin=-999999999
    g,ab,flux,flow={},{},{},{}
    assert len(lines)==935
    for row in lines:
        t=row.split()
        if t[0]=='Taylor':
            assert ball(t[1],'logRate')[1]<-129
        elif t[0]=='G':
            g[0 if t[1]=='inf' else int(t[1])]=ball(t[2],'value')
        elif t[0]=='AF':
            b,c,m,x,y=[ball(v,k) for k,v in zip(['b','c','gap','below','large'],t[1:],strict=True)]
            assert D('1.92568097')<b[0]<b[1]<D('1.92568098') and x[1]<0<y[0]<y[1]<D(1)/65
            assert c[0]-D('0.25')==m[0]>D('.00751')
            assert b[0].ln()*11 < (1-1/b[0]**2)*D('3.1415926535897932384626433832795028841971693993751')**2
            assert b[1].ln()*11 > (1-1/b[1]**2)*D('3.1415926535897932384626433832795028841971693993752')**2
        elif t[0]=='U':
            ab[int(t[1])]=[ball(v,k) for k,v in zip(['cost','low','high'],t[2:],strict=True)]
        elif t[0]=='flux':
            L,m,n=map(int,t[1:4])
            assert n==L**2
            path=Path(f'cert/flux{L}_{m}.txt')
            v=path.read_text().splitlines()
            assert len(v)==15*n and all(re.fullmatch(r'-?\d+ -?\d+',z) for z in v)
            flux[L,m]=ball(t[4],'delta'),ball(t[5],'Q')
        elif t[0]=='flow':
            _,tag,z,k,*values=t
            key=(tag,int(z),int(k))
            assert key not in flow and len(values)==(4 if int(k)==0 else 6)
            a,b,c=map(D,values[:3])
            assert 0<c<b<a<1 and 0<D(values[-1])<D('1e-50')
            flow[key]=(a,b,c)
            if int(k):
                prev=flow[tag,int(z),int(k)-1][0]
                drift=D(3 if tag=='S' else 1)/2*(1/prev.ln()-1/a.ln())
                assert values[4]==('+' if drift>0 else '-')
                assert abs(abs(drift)-D(values[3]))<D('1e-40')*(1+abs(drift))
        else:
            raise ValueError(row)
    assert set(g)==set(range(2,19))|{0,32,64}
    for l in [*range(2,10),16,32]:
        assert 0<g[l][1]<g[2*l][0]
        assert 1-g[l][1]/g[2*l][0] > D(1)/(65*l*l)
    assert g[64][1]<g[0][0]<D('.73408')
    assert set(ab)=={2,3,4,8,16,32,64}
    for cost,lo,hi in ab.values():
        assert cost[0]>0 and 0<lo[0]<hi[1]<1
    assert set(flux)=={(8,4),(8,7),(14,20),(16,26)}
    for d,q in flux.values():
        assert 0<d[0]<d[1]<D('.0585') and q[1]<D('-.0003')
    assert flux[8,4][0][1]<D('.019215') and flux[8,7][1][1]<D('-.06325')
    assert set(flow)=={(t,i,k) for t in 'SA' for i in [*range(5,201,5),23] for k in range(11)}
    assert flow['S',5,10][0].adjusted()==-172500
    assert flow['S',200,1][0]>flow['S',200,0][0]>flow['S',200,10][0]
    print('902 flow rows, determinant, drift, Abelian and Hessian inequalities passed',flush=True)
    check(g,flow)
if __name__=="__main__":
    assert __debug__
    lines=Path("logs/arb512.log").read_text().splitlines()
    assess(lines[1:-1])
