"""Leading currents and independence of the G factor at the future horizon.
Pure symbolic check of the principal terms of (3), cut geometry, and angular moments."""
import sympy as s
r,a,b,v,z,d,X,G,eps,w,u=s.symbols('r a b v z d X G eps omega u')
# X=projection A. f=0, V_Z=0, k_1=T_x=R_x=0. u=rv.
def currents(y,m,h,k,du):
    return s.expand((X*(k+d*y)-m)*b*r*v+X*h*du),s.expand(X*h*b*r*v+(X*(-k+d*y)+m)*du)
jt,js=currents(a*z,G*z/r,-a*d*z,0,r*b*v)
print('at horizon, jt and js leading',jt,js)
assert jt==-b*G*z*v and js==b*G*z*v
assert s.simplify((a+b)*jt+(a+b)*js)==0
assert s.simplify(s.diff(js,v)*b*v+s.diff(js,z)*a*z-(a+b)*js)==0
print('nonzero individually, combined time + radial divergence identically zero at order f^0')
# Horizon term in the integrated-by-parts formulation
P=s.Symbol('P')
F=lambda e:s.expand(e.diff(z)*a*z+e.diff(v)*b*v+e.diff(P)*(a+b)*P)
assert F(P*js/2).expand()==s.expand((a+b)*P*(js-jt)/2)
print('D(P js/r) at horizon',F(P*js/2))
# Outer common directions with phases factored, retaining leading d=O(1/r)
tt,ss=currents(-eps*a*z,G*z/r,-a*d*z,0,-eps*r*b*v)
for sign in [-1,1]:
    jt,js=[s.expand(h.subs(eps,sign)) for h in (tt,ss)]
    assert jt==-b*G*z*v and js==-sign*b*G*z*v
    assert (a+b)*jt-sign*(a+b)*js==0 or s.expand((a+b)*jt-sign*(a+b)*js)==0
    print('infinity',sign,'r^2 J/(zv)',s.simplify(2*js.subs(b,s.I*w)/(z*v)))
# General angular check from the inverse-metric variation on a cut
x,H,A,B,hp,bp,ap=s.symbols('x H A B Hdot Bdot Adot')
p=1-x*x
cut=A*s.Matrix([[s.exp(H)/p+p*s.exp(-H)*B*B,p*s.exp(-H)*B],[p*s.exp(-H)*B,p*s.exp(-H)]])
K=cut.inv()*(cut.diff(A)*ap+cut.diff(H)*hp+cut.diff(B)*bp)/2
assert s.simplify(K.trace()-ap/A)==0
assert s.simplify(K[0,1]-p**2*s.exp(-2*H)*bp/2)==0
assert s.expand(s.series(s.exp(-2*u*H)*(u*bp+u**2*b),u,0,3).removeO()).coeff(u,2)==b-2*H*bp
print('trace and mixed shear checked for arbitrary cut fields')
def moment(q):
    return sum(s.Rational(2,j+1)*v for (j,),v in s.Poly(q,x).terms() if j%2==0)
def L(j):return j*(j+1)
def dd(j):return s.legendre(j,x).diff(x,2)
tests=0
for i in range(2,7):
    for j in range(2,7):
        P=s.expand(p*dd(i)*dd(j)); total=0
        for c in range(2,i+j+1):
            t=moment(p**2*P*dd(c))/moment((p*dd(c))**2)
            m,n,k=map(L,(i,j,c))
            N=m*n*(m+n-2)-s.Rational(1,4)*(m+n-k)**2*(m+n+k-2)
            g=moment(s.legendre(i,x)*s.legendre(j,x)*s.legendre(c,x))*(2*c+1)/2
            assert t==N*g/(k*(k-2))
            total+=t*dd(c)
            tests+=1
        assert s.expand(P-total)==0
print('Gaunt numerator and exact reconstruction',tests,'angular projections through i,j=6')
assert s.expand(9*p-s.Rational(18,7)*dd(2)+s.Rational(6,35)*dd(4))==0
assert s.simplify(s.Rational(3,7)*3/s.sqrt(5)-30*s.sqrt(5)*s.Rational(3,350))==0
print('quadrupole polynomial, G and normalized identity PASS')
