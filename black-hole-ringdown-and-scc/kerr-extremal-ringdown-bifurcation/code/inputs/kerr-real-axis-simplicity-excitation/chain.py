from models import *
scale=10**10
end=9990000000
def readrow(row,detail=False):
    l,u,N,j,J=map(int,row[:5])
    assert 0<=l<u<=scale and N>=J>=j>=0
    a,h=R(l+u)/(2*scale),R(u-l)/(2*scale)
    a=a.mid()
    full=span(R(l)/scale,R(u)/scale)
    h=abs(full-a).upper()
    assert (a+R(0,h)).contains(full)
    w,A,p,q,g=[C(*row[i:i+2]).mid() for i in range(5,15,2)]
    r,t=map(lambda x:R(x).mid(),row[15:17])
    assert r>0 and t>0
    X,V=setup((a,h,w,A,p,q,g,r,t))
    Q,b=verify(X,V,N,j,J,detail)
    return (l,u,a,w,A,p,q,g,r,t,Q,b)
def center(B,s):
    l,u,a,w,A,p,q,*_=B
    return w+p*(s-a),A+q*(s-a)
def inside(B,D,s):
    w,A=center(B,s)
    v,H=center(D,s)
    g,r,t,Q,b=B[7:]
    G,Rd,Td=D[7:10]
    return abs(w-v)+r*Q<Rd and abs(A-H-G*(w-v))+abs(g-G)*r*Q+t*b<Td
def glue(B,D):
    assert B[1]==D[0]
    s=R(B[1])/scale
    assert inside(B,D,s) or inside(D,B,s)
