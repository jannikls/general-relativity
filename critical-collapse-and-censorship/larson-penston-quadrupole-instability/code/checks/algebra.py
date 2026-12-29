"""Symbolic CSS reduction, including compatibility and the characteristic pivots."""
import sympy as S
def run():
    a,n,z,q,s=S.symbols('a n z q s')
    g=1+q
    F=(1+q*a)/g
    N=z*n
    m=N-2*F
    L=1-a+m-q*N
    h=(1-a)*(2*F+(1-z)*n)/g
    H=(1+q*a)/(1-a)
    da=m-a*L-q*a*a*N
    dh=h*(2-(g+2*q*a)*N-2*L)
    dn=S.factor((dh-h.diff(a)*da-h.diff(z)*2*z*L)/h.diff(n))
    def D(f):return f.diff(z)*2*z*L+f.diff(a)*da+f.diff(n)*dn
    def zero(f):
        if S.cancel(f)!=0:raise ValueError(S.factor(f))
    xi=q*z
    Z=1+xi*(2*h*H-a*a)
    w=q*a*N-1
    # Compare independent constraints, normalized by W^2
    zero(D(Z)+2*q*a*N*Z)
    zero(w-(-xi*h-1+xi*a*m+xi*h*H))
    zero(xi*(da+a*L+a*a*(q*N-1))+q*xi*h+xi*a*a-q*N+xi*h*H)
    zero(xi*(D(m)+m*L+m*a*(q*N-1))-q*(D(N)+N*w)-2*xi*h*H+g*xi*h+xi*m*m-q*q*N*N)
    zero((D(h)/h+2*L+2*w)+g*N)
    zero((D(h)/h+2*L+2*a*(q*N-1))+g*(2*a+m))
    P=(1-q*q)*n*n+(q-3-(5*q+1)*a)*n+(3*q+1)*a+2
    zero(S.cancel((1-z)*g*dn).subs(z,1)-2*P)
    zero(da.subs({z:0,a:-2/(1+3*q)}))
    zero((q*(m+2*a)+4*a-N-2+(2*s*(1-a)+L+a*(q*N-1))-w+2*(1-a)*(1-s)).subs(z,1))
    zero((-3-s*(1-a)-2*a).subs(a,-2/(1+3*q))-(1-9*q-3*s*g)/(1+3*q))
    # Newtonian change to X and GHJ normalization
    zero((L-da/(1-a)-1).subs(q,0))
    zero((2*z*(1-a)*(h/(2*(1-a)**2)-1/(1-a))-N*(1-z)).subs(q,0))
    # Angular stress alone cannot remove the eigenvalue in the acoustic row.
    # Check homothety identity at w=-c in the regular future chart.
    c,V,p=S.symbols('c V p')
    normal=S.symbols('w')
    inv=S.Matrix([[c*V,c],[1,normal]])
    metric=inv.inv()*S.diag(-1,1)*inv.inv().T
    # e rows above. K has vector components (1,0) in coordinate order.
    grad=metric.inv()*S.Matrix([2*metric[0,0],metric[0,0].diff(normal)*p])
    zero(grad[1].subs(normal,-c))
    zero((2-grad[0]/2).subs(normal,-c)-(2+p/(1+c*V)))
    print('PASS background constraints, sonic polynomial, acoustic index, transport threshold, GHJ variables, null nonaffinity')
if __name__=='__main__':run()
