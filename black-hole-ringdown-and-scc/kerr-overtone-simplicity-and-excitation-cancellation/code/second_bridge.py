from second_panels import *
from samples import points,path
ctx.prec=860
assert (core.ROOT/'ep.csv').read_text().split(',')[:6]==['265','-2','2','2','4','11000']
w,A,a=X=points.ep()
err=R('1e-48')
assert R('.89766735')<a.real+R(0,err)<R('.89766736')
assert R('.00863063')<a.imag+R(0,err)<R('.00863064')
# Redo cluster / panels at 176 bits, verify tail inequalities independently.
ctx.prec=176
models.tail=test_tail
G=points.jets(-2,2,2,X,200,4)[1]
g=-G[0]/G[1]
r=R('.009')
T=24*r*r
D=(0,0,a,w,A,0,0,g,r,T)
Q,b=models.verify(X,[(0,r,0),(0,g*r,T),(4*r*r,0,0)],850,4,190,double=True)
assert err<min(r,4*r*r) and (1+abs(g))*err<T
assert Q<R('.740')
print('cluster Q',Q,'angular',b)
start=R('.897667')
node=lambda l:start+I*R(l)/10**6
ratio=[]
L=[]
for n in [5,6]:
    roots=[]
    for j,row in enumerate(csv.reader(open(core.ROOT/f'vertical{n}.csv'))):
        l,u=map(int,row[:2])
        assert l<u and (l==0 if not j else roots[-1][1]==l)
        s=(node(l)+node(u))/2
        h=max(abs(s-node(l)).upper(),abs(s-node(u)).upper())
        assert (s.imag+R(0,h)).contains(fmpq(l,10**6)) and (s.imag+R(0,h)).contains(fmpq(u,10**6))
        W,H,p,q,k=[C(*row[i:i+2]).mid() for i in range(2,12,2)]
        d,t=[R(y).mid() for y in row[12:14]]
        m,z=models.verify([W,H,s],[(p*I*h,d,0),(q*I*h,k*d,t),(I*h,0,0)],710,n,130)
        c=[l,u,s,W,H,p,q,k,d,t,m,z,h]
        old=roots[-1] if j else chain.readrow(next(v for v in path(n) if int(v[0])<=8976670000<=int(v[1])))
        ratio.append(min(fit(c,old,node(l)),fit(old,c,node(l))))
        roots.append(c)
    assert len(roots)==14 and u==8450 and abs(node(u)-a)<4*r*r
    ratio.append(fit(c,D,node(u)))
    assert ratio[-1]<R('.475265' if n==5 else '.552383')
    print('entry',n,ratio[-1])
    L.append(roots)
seps=[]
for c,d in zip(*L,strict=True):
    assert c[:2]==d[:2]
    seps.append((abs(c[3]-d[3])-sum(abs(v[5])*v[12]+v[8]*v[10] for v in [c,d])).lower())
print('entry spin distance',abs(node(u)-a),'attachments',len(ratio),'worst',max(ratio),'least separation',min(seps))
assert min(seps)>R('.0091887') and max(ratio)<1
assert abs(node(u)-a)<R('.000180637')
