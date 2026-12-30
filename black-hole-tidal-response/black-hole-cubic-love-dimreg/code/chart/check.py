from additional import generator,fresh,ranktest
import json,sys
from four import *
from curvature import sample
from flint import arb
ctx.prec=256
enclosures=0
def check(a,b):
    global enclosures
    z=a-b
    assert z.contains(0) and z.rad()<arb(2)**-192
    enclosures+=1
def ratio(a):
    s=str(a).split('/')
    return Q(int(s[0]),int(s[1]) if len(s)==2 else 1)
def scan():
    fits={};omitted={};tables={};swaps=0;different=0
    for ranks,colors in [('2222','EEBB BBBB EEEE'),('2224','BBBB EEEE EEBB BBEE'),('2233','BBBB EEEE EEBB BBEE'),('2323','EEBB')]:
        for color in colors.split():
            kind=color+ranks;system=[];bad=[];data={}
            for labels in rows(kind):
                op=ops(kind,labels)
                parts=weak(labels)
                poly=sum(parts,zero);val=mean(poly)
                for idx,label in enumerate(labels):
                    if label[0]!=('B' if 'B' in color else 'E'):continue
                    other=labels[:idx]+labels[idx+1:]+[label]
                    alt=sum(weak(other),zero)
                    assert mean(alt)==val and not (alt-poly).integral()(1)
                    swaps+=1
                    if kind=='BBEE2224' and idx==0:
                        different+=int(poly!=alt)
                        stored=alt
                if kind!='BBEE2224':stored=poly
                system.append(op+[val])
                bad.append(op+[val-mean(parts[2])])
                data[','.join(labels)]=[list(map(str,op)),str(val),list(map(str,stored)) or ["0"]]
                check(sum((arb(poly[i])/(i+1) for i in range(0,len(poly),2)),arb(0)),arb(val))
            vec=fit(system)
            for rec in system:check(sum((arb(x)*arb(y) for x,y in zip(vec,rec)),arb(0)),arb(rec[-1]))
            tables[kind]=data;fits[kind]=vec
            print(kind,len(data),vec,file=sys.stderr,flush=True)
            if kind=='EEBB2222':
                system[0][-1]+=1
                assert Matrix(system).rank()==4
            if ranks in ('2233','2323'):omitted[kind]=fit(bad)
            if ranks=='2323':
                mutant=fit(bad)
                changed=sum(r!=z for r,z in zip(bad,system))
    assert fits['EEBB2222']==[Q(64,2835),Q(-64,2835),Q(-608,42525)]
    for rank in ['2222','2224','2233']:
        assert fits['EEEE'+rank]==fits['BBBB'+rank]
        if rank!='2233':assert not any(fits['EEEE'+rank])
    for rank in ['2224','2233']:assert fits['EEBB'+rank]==fits['BBEE'+rank]
    assert sum(fits['EEBB2224'])==0
    a,b=fits['EEEE2233'],fits['EEBB2233']
    def diff(c):return [2*(x-y)-z for x,y,z in zip(a,b,[c[0],c[1]+c[2],c[3]+c[4]])]
    assert not any(diff(fits['EEBB2323'])) and all(diff(mutant)) and changed==62
    aligned=weak(['E20','E20','B20','B20'])
    assert mean(aligned[0])==Q(8192,99225)==-mean(aligned[1])
    a,b=omitted['EEEE2233'],omitted['EEBB2233']
    assert a==omitted['BBBB2233'] and b==omitted['BBEE2233']
    assert not any(diff(mutant))
    coherent={key:list(map(str,x)) for key,x in omitted.items()}
    a,b=fits['EEEE2233'],fits['EEBB2233']
    assert different==23
    return dict(coherent=coherent,swaps=swaps,different=different,rows=tables,fits={k:list(map(str,v)) for k,v in fits.items()},noShift=list(map(str,mutant)),mismatch=list(map(str,diff(mutant))),changed=changed,noContact=str(mean(aligned[0])))
def spin():
    # An unisolvent set for forms separately quadratic on STF x STF.
    def st(a,b,c,d,e):return [[a,c,d],[c,b,e],[d,e,-a-b]]
    I=range(3)
    def evalpair(e,b):
        ip=lambda u,v:sum(u[i][j]*v[i][j] for i,j in product(I,repeat=2))
        w=ip(e,e)*ip(b,b)-ip(e,b)**2
        X=lambda i,j,k:e[j][(i+1)%3]*b[k][(i+2)%3]-e[j][(i+2)%3]*b[k][(i+1)%3]
        flux=[sum(X(i,j,j) for j in I) for i in I];p2=sum(i*i for i in flux)
        def T(i,j,k):
            return sum(X(*u) for u in permutations((i,j,k)))*Q(1,6)-Q(1,15)*((i==j)*flux[k]+(i==k)*flux[j]+(j==k)*flux[i])
        spin=2*sum(T(*u)**2 for u in product(I,repeat=3))
        comm=sum(sum(e[i][k]*b[k][j]-b[i][k]*e[k][j] for k in I)**2 for i,j in product(I,repeat=2))
        assert comm==2*p2 and w==spin+Q(4,5)*p2
        val=Q(64,2835)*w-Q(608,42525)*comm
        assert val==Q(64,2835)*spin-Q(64,6075)*p2
        return w,comm,p2,spin,val
    basis=[st(*(int(i in ij) for i in range(5))) for n in (1,2) for ij in combinations(range(5),n)]
    for a,b in product(basis,repeat=2):evalpair(a,b)
    circ=evalpair(st(-2,1,0,0,0),st(0,0,0,3,0))
    assert circ[-1]==Q(64,525) and circ[-1]*Q(9,8)==Q(24,175)
    return list(map(str,circ))
def matching():
    records=list(map(json.loads,open(sys.argv[1])))
    assert len(records)==21
    res=[];symmetric=[];ms=[]
    for i,r in enumerate(records):
        labels=r['legs'].split(',');w=r['N']-1
        val=mean(sum(weak(labels),zero));factor=bridge(labels)
        symmetric.append(val*factor)
        ms.append(ratio(r['ms']))
        assert r['I0'][w+1]=='0' and r['order']>=2
        p=-arb(ratio(r['IprimeRaw']))/w
        for _,n,_,_,rr,v in r['residues']:p+=arb(ratio(rr))*arb(ratio(v))/(w-n)
        check(p,arb(ratio(r['point'])))
        H=sum((arb(ratio(x))/(w+1-j) for j,x in enumerate(r['I0']) if j!=w+1),arb(0))
        check(H,arb(ratio(r['horizon'])));check(-(H+p)/4,arb(ms[-1]))
        quotient=None
        if i<7:
            q=ms[-1]/symmetric[-1]
            assert q==1+sum(Q(1,int(s[1])) for s in labels if s[0]=='B')/w
            quotient=str(q)
        res.append([str(val),str(factor),str(symmetric[-1]),quotient])
    assert [z[-1] for z in res[:7]]=='9/8 16/15 11/10 13/12 43/40 7/6 25/24'.split()
    for i in range(7,11):assert ms[i]==symmetric[i] and (ratio(records[i]['raw'])!=ms[i])==(i!=10)
    r0,r2,rb=[ratio(records[i]['residues'][0][4]) for i in (11,12,13)]
    assert [r0,r2,rb]==[Q(128,105),Q(-256,105),Q(48,35)]
    for j,r in enumerate([r0,r2],11):
        assert ms[j]-Q(9,8)*symmetric[j]==r*rb/1080!=0
    assert ms[13]==2*rb**2/540==Q(128,18375) and not symmetric[13]
    for i,j in [(0,15),(0,16),(11,17),(0,19),(11,20)]:
        assert ms[i]==ms[j] and records[i]['horizon']!=records[j]['horizon'] and records[i]['point']!=records[j]['point']
    assert ms[11]==ms[14] and ms[2]==ms[18] and not records[18]['residues']
    return res
def nut():
    # Project da on the constant harmonic. Divide out 2*(x+1)^2.
    for l in range(2,5):
        e='E'+str(l)+'0';b='B'+str(l)+'0'
        F,K,_=linear(e);_,_,S=linear(b)
        U=pairs(e,b)[0,0][3]/norm((l,0))
        flux=d(U)+2*div(U,p)+(K-2*F)*(d(S)+2*div(S,p))+2*d(F)*S
        assert not flux
    return True
if __name__=='__main__':
    out=scan()
    out.update(ward=generator(check,arb),extra=fresh(map(json.loads,open(sys.argv[2])),ratio),
               dimensionalFit=ranktest(list(map(json.loads,open(sys.argv[1]))),ratio))
    out.update(nut=nut(),binary=spin(),bridge=matching(),arb=enclosures,ricci=sample())
    print(json.dumps(out,sort_keys=True,indent=1))
