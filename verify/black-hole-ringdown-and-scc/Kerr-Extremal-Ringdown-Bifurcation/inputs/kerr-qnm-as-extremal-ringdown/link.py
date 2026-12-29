from chain import *
import points,csv
def path(n):return list(csv.reader(open('path1%d.csv'%n)))
def star():
    sector[0]=1
    row=open('ep.csv').read().strip().split(',')
    ctx.prec=680
    X=[C(*row[i:i+2]) for i in [6,8,10]]
    F,G,*_=points.prove((-2,2,1),X,13498,1,h='1e-45',rho='1e-9')
    _,_,B,D=points.reduced(F,G)
    print("EP",X[2].str(19),X[0].str(19),"splitting",(-B/D).sqrt().str(14))
    return X
def double(X,r,h):
    ctx.prec=138
    F,G=points.jets(-2,2,1,X,200,1)
    g=-G[0]/G[1]
    q,b=verify(X,[(0,r,0),(0,g*r,4*r*r),(h,0,0)],850,1,190,False,True)
    print("quadratic ratio",q.str(6))
    return g
def bridge():
    X=star()
    w,A,a=X
    start=R('.995131')
    r=R('.003')
    g=double(X,r,r*r)
    assert (2+abs(g))*R('1e-45')<r*r
    prev=None
    for i,rows in enumerate(zip(*[list(csv.reader(open(ROOT/f'vertical{n}.csv'))) for n in (1,2)],strict=True)):
        pair=[]
        for n,row in zip((1,2),rows):
            l,u=map(int,row[:2])
            assert 0<=l<u<=990
            s=start-I*R(u+l)/2000000
            h=abs(span(R(l)/10**6,R(u)/10**6)+s.imag).upper()
            W,H,p,t,k=[C(*row[j:j+2]).mid() for j in range(2,12,2)]
            d,e=map(lambda x:R(x).mid(),row[12:14])
            assert d>0 and e>0
            Y=[W,H,s]
            Q,c=verify(Y,[(-p*I*h,d,0),(-t*I*h,k*d,e),(-I*h,0,0)],850,1,190)
            B=(l,u,s,W,H,p,t,k,d,e,Q,c)
            if i==0:
                assert l==0
                D=readrow(next(x for x in path(n) if int(x[0])<=9951310000<=int(x[1])))
                assert inside(D,B,start) or inside(B,D,start)
            else:
                D=prev[n-1]
                node=start-I*R(l)/10**6
                assert D[1]==l and (inside(D,B,node) or inside(B,D,node))
            pair.append(B)
        assert pair[0][:2]==pair[1][:2]
        assert abs(pair[0][3]-pair[1][3])>sum(abs(D[5])*h+D[8]*D[10] for D in pair)
        prev=pair
    z=start-I*R(990)/10**6
    assert u==990 and abs(z-a)<r*r
    for B in prev:
        W,H=center(B,z)
        assert abs(W-w)+B[8]*B[10]<r
        assert abs(H-A-g*(W-w))+abs(g-B[7])*B[8]*B[10]+B[9]*B[11]<r*r
    print('real pair into EP cluster',i+1,'panels per branch')
