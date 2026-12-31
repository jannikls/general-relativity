from samples import *
def bridge(X):
    w,A,a=X
    ctx.prec=128
    F,G=points.jets(-2,2,2,X,200,4)
    g=-G[0]/G[1]
    r=R('.009')
    q,b=verify(X,[(0,r,0),(0,g*r,24*r*r),(4*r*r,0,0)],850,4,190,double=True)
    assert (2+abs(g))*R('1e-48')<24*r*r
    start=R('.897667')
    prev=None
    for i,rows in enumerate(zip(*[list(csv.reader(open(ROOT/f'vertical{n}.csv'))) for n in (5,6)],strict=True)):
        pair=[]
        for n,row in zip((5,6),rows):
            l,u=map(int,row[:2])
            assert 0<=l<u<=8450
            s=start+I*R(u+l)/2000000
            h=abs(span(R(l)/10**6,R(u)/10**6)-s.imag).upper()
            W,H,p,t,k=[C(*row[j:j+2]).mid() for j in range(2,12,2)]
            d,e=map(lambda x:R(x).mid(),row[12:14])
            assert d>0 and e>0
            Y=[W,H,s]
            Q,c=verify(Y,[(p*I*h,d,0),(t*I*h,k*d,e),(I*h,0,0)],710,n,130)
            B=(l,u,s,W,H,p,t,k,d,e,Q,c)
            if i==0:
                assert l==0
                D=readrow(next(x for x in path(n) if int(x[0])<=8976670000<=int(x[1])))
                assert inside(D,B,start) or inside(B,D,start)
            else:
                D=prev[n-5]
                node=start+I*R(l)/10**6
                assert D[1]==l and (inside(D,B,node) or inside(B,D,node))
            pair.append(B)
        assert pair[0][:2]==pair[1][:2]
        assert abs(pair[0][3]-pair[1][3])>sum(abs(D[5])*h+D[8]*D[10] for D in pair)
        prev=pair
    z=start+I*R(8450)/10**6
    assert u==8450 and abs(z-a)<4*r*r
    for B in prev:
        W,H=center(B,z)
        assert abs(W-w)+B[8]*B[10]<r
        assert abs(H-A-g*(W-w))+abs(g-B[7])*B[8]*B[10]+B[9]*B[11]<24*r*r
    print('real pair into EP cluster',i+1,'panels per branch, quadratic dominance ratio',q.str(7))
if __name__=='__main__':
    ctx.prec=860
    bridge(points.ep())
