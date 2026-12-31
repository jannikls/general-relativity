"""Balanced multiplication of the same rigorously enclosed transfer matrices."""
def shoot(module,w,A,a,g,T,n):
    m=module
    m.ctx.cap=2
    y,v=m.initial(w,A,a,g,T,n)
    D=m.ode(m.S([w,1]),m.S([A,g]),a)
    t=m.R(T)
    matrices=[]
    while t>0:
        z=m.match+m.ray*t
        dt=min(t,(min(abs(z).lower(),abs(z-1).lower(),m.R(80))/18).mid())
        if dt<t and t-dt<m.R('.00001'):dt=t/2
        u=(t-dt).mid()
        f,j=m.advance(D,z,m.ray*(u-t),m.S([1]),m.S([0]))
        l,k=m.advance(D,z,m.ray*(u-t),m.S([0]),m.S([1]))
        matrices.append((f,l,j,k))
        t=u
    def merge(ms):
        if len(ms)==1:return ms[0]
        mid=len(ms)//2
        a,b,c,d=merge(ms[:mid])
        e,f,g,h=merge(ms[mid:])
        return e*a+f*c,e*b+f*d,g*a+h*c,g*b+h*d
    f,l,j,k=merge(matrices)
    return f*y+l*v,j*y+k*v
