"""Comoving spherical equations. D denotes 2tl d/dt."""
def rows(q,s,t,a,h,n,m,l,H,y,b,u):
    B=s*(1-a)
    w=u+(3-B-a)*y+(1-q*a)*b
    dy=u-(B+a)*y-q*a*b
    r=m*(w+(q-1)*b-2*y)-(B*b+2*(dy+B*y))
    # h[(H-q)y+q b(H+q)-q(1+q)b] = h[(H-q)y+q b(H-1)]
    z=n*(w+(1-q)*b+2*y)-a*u+h*((H-q)*y+q*(H-1)*b)
    db=t*(z-B*u-r)+w/q
    du=(1-t)*(r-(l+q*a*t*n)*u)-db
    return dy,db,du
