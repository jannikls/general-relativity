"""Compare every shared numerical field with the independent enclosures."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import re,os
os.chdir(Path(__file__).resolve().parent)
A,B,E=Path('../reduction'),Path('../bridge'),Path('.')
getcontext().prec=110
getcontext().Emin=-999999999
getcontext().Emax=999999999
def fields(line):
    return {k:(D(lo).scaleb(-int(n)),D(hi).scaleb(-int(n))) for k,lo,hi,n in re.findall(r'(\w+)=\[(-?\d+),(-?\d+)\]e-(\d+)',line)}
def intersect(x,p,r='1e-45'):
    d=abs(x)*D(r)
    assert p[0]<=x+d and x-d<=p[1],(x,p)
def table(bits):
    rows=(E/f'independent{bits}.log').read_text().splitlines()
    assert rows[-1]=='PASS' and len(rows)==1197
    g,grid,steps,hit,inputs,area,signed,circle,slide,gains={},{},{},{},{},{},{},{},{},{}
    for line in rows[:-1]:
        k,*a=line.split()
        if k=='grid':grid[tuple(a[:3])]=list(map(D,a[3:]))
        elif k=='step':steps[tuple(a[:3])]=list(map(D,a[3:]))
        elif k=='entry':hit[tuple(a[:2])]=tuple(map(int,a[2:]))
        elif k=='input':inputs[tuple(a[:2])]=D(a[2])
        elif k=='G':g[a[0]]=D(a[1])
        elif k=='doubling':gains[int(a[0])]=D(a[1])
        elif k=='budget':
            cost,q,tail=map(D,a)
            assert 0<cost<D(1)/65 and 0<q<1 and 0<tail<D('1e-74')
        elif k=='drift':root,c0=map(D,a)
        elif k=='window':cuts=list(map(D,a))
        elif k=='trial':
            assert a[0]=='1024'
            delta,value=map(D,a[1:])
        elif k=='perturbed':new,ray=map(D,a)
        elif k=='area':area[tuple(a[:2])]=D(a[2])
        elif k=='slide':slide[int(a[0])]=tuple(map(int,a[1:]))
        elif k=='quartet':assert D(a[0])>0
        elif k=='signed':signed[a[0]]=D(a[1])
        elif k=='circle':circle[a[0]]=list(map(D,a[1:]))
        else:raise ValueError(line)
    assert len(g)==64 and len(grid)==902 and len(steps)==151 and len(inputs)==8
    assert len(gains)==31 and len(signed)==5 and len(circle)==7 and len(area)==10
    assert slide=={n:(12*n**6,6*n**4//4) for n in (2,4,6,8)}
    assert 0<new<D('.0192147')<delta<D('.019215') and value<ray<D('-.00025')
    assert set(g)=={'inf'}|set(map(str,range(2,65)))
    for n in range(2,33):
        x=g[str(n)];y=g[str(2*n)]
        assert D(n*n)*(1-x/y)>D(1)/65 and abs(D(n*n)*(y/x).ln()-gains[n])<D('1e-40')
    assert g['64']<g['inf']<D('.73408')
    assert D('1.92568097')<root<D('1.92568098') and c0>D('.25751')
    assert len(hit)==8
    for z,first,center in zip(('23','30','40','60'),(6,9,13,21),(8,11,14,22)):
        assert hit['1',z]==(first,center) and hit['0',z]==(0,0)
        for group in ('0','1'):
            for k in range(1,1+(center if group=='1' else 24)):
                u,_,_,o,e=steps[group,z,str(k)]
                assert (u<D('.2002245631455311'))==(group=='1' and k>=first)
                assert (5*o+e<1)==(group=='1' and k==center)
    for line in (A/'logs/arb512.log').read_text().splitlines():
        t=line.split()
        if t[0]=='flow':
            x=grid[tuple(t[1:4])]
            y=list(map(D,t[4:7]))
            if t[3]!='0':y.append(D(t[8]+t[7]))
            for v,w in zip(x,y,strict=True):
                assert abs(v-w)+abs(v)*D('1e-45')<abs(w)*D('1e-42'),(t[:4],v,w)
        elif t[0]=='G':intersect(g[t[1]],fields(line)['value'])
        elif t[0]=='U':
            for v,p in zip(circle[t[1]],fields(line).values(),strict=True):intersect(v,p)
        elif t[0]=='AF':
            for k,x in [('b',root),('c',c0),('large',cost)]:intersect(x,fields(line)[k])
        elif t[:3]==['flux','8','4']:
            intersect(delta,fields(line)['delta']);intersect(value,fields(line)['Q'])
    zlist=iter(['23','23','30','30','40','40','60','60'])
    seen=0
    for line in (B/'logs/arb512.log').read_text().splitlines():
        t=line.split();f=fields(line)
        if t[0]=='start':
            group=t[1];z=next(zlist);intersect(inputs[group,z],f['b'])
        elif t[0]=='step':
            seen+=1
            for key,x in zip(('c1','c2','c3','odd','even'),steps[group,z,t[1]],strict=True):
                intersect(x,f[key],'1e-22')
        elif t[0]=='weak':intersect(signed[t[1][2:]],f['signed'])
        elif t[0]=='rates':
            for x,k in zip(cuts,('suCut','abCut','suMatchCut'),strict=True):intersect(x,f[k])
        elif t[0]=='area':intersect(area[t[1],t[2][2:]],f['logBound'])
    assert seen==len(steps)
    print(bits,'bits. Both computations agree with the independent check.')
    return rows
if __name__=="__main__":
    assert __debug__
    differences=[]
    a,b=table(256),table(512)
    for x,y in zip(a,b,strict=True):
        if x!=y:
            u=x.split();v=y.split()
            assert u[:4]==v[:4] and u[0]=='grid'
            differences.append(u[1:4])
            for i,j in zip(u[4:],v[4:],strict=True):
                assert abs(D(i)-D(j))<(abs(D(i))+abs(D(j)))*D('1e-45')
    assert sorted(differences)==[['A','185','10'],['A','200','10']]
    print("All cross-precision intervals overlap.")
