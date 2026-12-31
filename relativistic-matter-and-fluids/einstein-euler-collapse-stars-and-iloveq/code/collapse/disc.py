import sympy as m
z,v,w,c,s,r=m.symbols('z v w c s r')
g=1+c*c
def fd(c):
    j=-w*g*v/z/(1-v*v)
    h=w*g*(1+v*v+v/z)/(1-v*v)
    d=z*(1+c*v)+v+c
    return -(1+c*v)*h-(v+c)*z*j-2*c*v+2*c/g*(d*j+v+c),d,1+j-h
def son(f):
    return m.factor(f.subs({z:(c-s)/(1-c*s),v:s,w:2*c*(c-s)*(1+c*s)/g**2/(1-s*s)}))
f,d,l=fd(c)
p=son(f/d)
f,d,_=fd(-c)
dz,dv,dw=son(z*l),(1-s*s)*(p+r)/2,son(w)*g*(p-r)/(2*c)
assert son(d)==0 and son(f)==0
eq=m.factor(sum(b*son(m.diff(f-r*d,a)) for a,b in zip([z,v,w],[dz,dv,dw])))
q=m.Poly(eq,r)
disc=m.factor(m.discriminant(q))
if __name__=="__main__":print(disc)
