"""Orthonormal frame, conformal metric. Build mixed-index curvature matrices."""
import sympy as s
w,b,z,u,v,du,dv=s.symbols('w b z u v du dv')
N,M=s.symbols('N M')
def cyc(i):return (i+1)%3,(i+2)%3
n=[N,M,0];d=[u,v,-u-v]; dd=[du,dv,-du-dv]
def D(x):return s.expand(sum(s.diff(x,y)*t for y,t in zip((N,M,u,v),(2*N*u,2*M*v,du,dv))))
L=[];A=[]
for i in range(3):
 j,k=cyc(i)
 L.append((n[i]-n[j]-n[k])/2)
 a=s.zeros(4);a[i+1,0]=a[0,i+1]=d[i];a[j+1,k+1]=L[i];a[k+1,j+1]=-L[i];A.append(a)
cs=0;rr=0
for i in range(3):
 j,k=cyc(i)
 comm=A[j]*A[k]-A[k]*A[j]
 cs+=s.trace(A[i]*(-n[i]*A[i]+s.Rational(2,3)*comm))
 T=A[i].applyfunc(D)+d[i]*A[i]
 R=-n[i]*A[i]+comm
 rr+=2*s.trace(T*R)
 assert s.expand(R[0,i+1]+n[i]*d[i]+L[k]*d[j]+L[j]*d[k])==0
 assert s.expand(R[j+1,k+1]+n[i]*L[i]-d[j]*d[k]+L[j]*L[k])==0
assert s.expand(D(cs)-rr)==0
G=s.factor(-2*cs)
print('G =',G)
print('dG + 2 Tr(Omega^2) =',s.expand(D(G)+2*rr))
e=s.symbols('e')
lin=s.expand(s.series(G.subs({N:w*s.exp(2*b*e),M:w*s.exp(-2*b*e),u:z*e,v:-z*e}),e,0,3).removeO())
print('helical quadratic term:',s.factor(lin))
assert s.expand(lin-16*w*e**2*(z**2-4*w**2*b**2))==0
# Tachyonic mode action, split gauge and metric around the isotropic configuration
g,p,P,t,r,C,c,a,k=s.symbols('g p P t r C c a k')
X=[p+e*t,p-e*t,p];Y=[P+e*r,P-e*r,P];E=[1+2*e*b+2*e**2*b**2,1-2*e*b+2*e**2*b**2,1]
W=g*X[0]*X[1]*p+w*(X[0]-X[1])**2/2
B=[-g*X[1]*p-w*(X[0]-X[1]),-g*X[0]*p+w*(X[0]-X[1]),-g*X[0]*X[1]]
L2=s.expand((C*c*W+sum((E[1-i if i!=2 else 2]*Y[i]**2-E[i]*B[i]**2)/2 for i in range(3)))).coeff(e,2).subs(w,-k/2).expand()
print('YM+CS quadratic:',s.collect(L2,[t**2,b*t,b*r,b**2]))
assert s.expand(L2-(r*r-(k*k+2*g*p*k+C*c*(k+g*p))*t*t+4*b*(g*p*p*(g*p+k)*t-P*r)+2*b*b*(P*P-g*g*p**4)))==0
print('PASS')
