"""Independent Lagrange interpolation in exact grid coordinates with Arb,
using only replayed node enclosures, plus a separate audit of chart radii."""
from second_panels import *
import band
from math import factorial
from flint import acb_poly as poly
def disks():
    ctx.prec=128
    vals=[]
    for j,row in enumerate(csv.reader(open(core.ROOT/'bandpaths.csv'))):
        n=5+j//12
        z=R(89525+50*(j%12))/100000
        b,_=rowcheck(row)
        assert abs(b[2]-z)+R('.00025')+R('.00175')<R('.002005')
        assert b[2]-R('.002005')>R(b[0])/scale and b[2]+R('.002005')<R(b[1])/scale
        q=chain.readrow(next(v for v in band.path(n) if R(v[0])/scale<z<R(v[1])/scale))
        assert fit(q,b,z)<1 and int(row[3])==n
        assert abs(b[3])+abs(b[5])*R('.002005')+b[8]<R('1.1')
        vals.append(band.logbound(b,R('.002005')).upper())
    assert len(vals)==24 and max(vals)<R('1022.671')
    print('log inverse upper',max(vals))
    assert (1100+R(10).log())*36/34<1300

def interpolate(ids,f,t):
    out=C(0)
    for k in ids:out+=f[k]*prod((t-i)/(k-i) for i in ids if k!=i)
    return out

def main():
    disks()
    ctx.prec=224
    raw=list(csv.reader(open(core.ROOT/'bandnodes.csv')))[1:]
    values={int(v[0])-8950000:v for v in raw}
    assert sorted(values)==sorted(list(range(0,60001,1000))+[25001,25100]) and len(raw)==63
    logs=[]
    for j in [7,10]:
        f={k:C(r[j],r[j+1]) for k,r in values.items()}
        assert all(1<abs(z)<10 for z in f.values())
        L={i:z.log() for i,z in f.items()}
        ids=[25000]
        mx=R(0)
        for k in [25001,25100]+sorted(set(values)-{25000,25001,25100},key=lambda i:abs(i-25000)):
            known=sorted(ids,key=lambda i:abs(i-k))[:5]
            err=2600*prod(abs(R(k-i))/17500 for i in known)
            dist=abs(interpolate(known,L,R(k))-L[k])
            mx=max(mx,(dist+err).upper())
            assert dist+err<2*R.pi()
            ids.append(k)
        print('lift maximum',mx)
        assert mx<R('.437')
        logs.append(L)
    # Independent squared gaps directly from omega components
    gap={k:abs(C(*v[1:3])-C(*v[4:6]))**2 for k,v in values.items()}
    tables=list(csv.reader(open(core.ROOT/'continuous.csv')))[1:]
    assert len(tables)==600
    allcells=[]
    for i in range(60):
        start=max(0,min(i-7,45))
        ids=[k*1000 for k in range(start,start+16)]
        # local variable measured in grid steps from the left node of this block
        X=poly([R(15)/2,1])
        basis=[prod(X-l for l in range(16) if l!=j)*(R((-1)**(15-j))/(factorial(j)*factorial(15-j))) for j in range(16)]
        fs=[sum(y[k]*p for k,p in zip(ids,basis)) for y in [*logs,gap]]
        for k in range(i*1000,(i+1)*1000,25):
            t=R(2*k+25-2*ids[0])/2000
            rad=R(1)/80
            radius=R(0,rad)
            assert radius.contains(rad) and radius.contains(-rad)
            q=prod((abs(t-j)+rad)*2/35 for j in range(16))
            def bound(p,c):
                # Translate polynomial via composition then sum absolute remainders
                h=p(poly([t-R(15)/2,1]))
                real=sum(abs(h[d].real)*rad**d for d in range(1,16))+c*q
                imag=sum(abs(h[d].imag)*rad**d for d in range(1,16))+c*q
                return h[0]+C(R(0,real),R(0,imag))
            a,b=[bound(p,2600) for p in fs[:2]]
            g=bound(fs[-1],5).real.sqrt()
            row=tables[k//100]
            assert list(map(int,row[:2]))==[8950000+100*(k//100),8950100+100*(k//100)]
            z=a.exp()+b.exp()
            v=[a.real.exp(),b.real.exp(),abs(z),g]
            for j,u in zip([4,7,10,11],v):assert R(row[j]).overlaps(u)
            for j,u in zip([2,5,8],[a.exp(),b.exp(),z]):assert C(*row[j:j+2]).overlaps(u)
            allcells.append((8950000+k,v))
    assert len(allcells)==2400
    pos=[]
    for j,(lo,hi,l,r) in enumerate([('6.98309','6.98310',8989400,8989700),('7.60766','7.60767',8994900,8995300),('.48','.804',8950000,9010000),('.06667299','.06667303',8969000,8969300)]):
        f=min if j==3 else max
        a=f(v[j].lower() for k,v in allcells)
        b=f(v[j].upper() for k,v in allcells)
        low=min(v[j].lower() for k,v in allcells)
        possible=[k for k,v in allcells if (not v[j]>b if j==3 else not v[j]<a)]
        print(j,'uniform lower',low.str(14),'extremum',a.str(16),b.str(16),'positions',min(possible),max(possible)+25)
        assert R(lo)<a<=b<R(hi)
        if j==2:
            assert low>R('.48484') and b<R('.801956')
        else:
            assert l<min(possible)<=max(possible)+25<r
            limits={0:('6.98309503','6.98309521',8989525,8989600),
                    1:('7.60766638','7.60766660',8995050,8995150),
                    3:('.06667300538','.06667300651',8969150,8969225)}
            low2,high2,l2,r2=limits[j]
            assert R(low2)<a<=b<R(high2) and l2<=min(possible)<=max(possible)+25<=r2
            pos.append((min(possible),max(possible)+25))
    c=R((core.ROOT/'ep.csv').read_text().split(',')[10])+R(0,R('1e-48'))
    assert R(pos[2][1])/10**7<c<R(pos[0][0])/10**7 and pos[0][1]<pos[1][0]
    print('strict separation',c)
if __name__=='__main__':main()
