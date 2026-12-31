"""Untrusted double precision predictors only. No imports by verifier."""
import cmath as cm
import math
seeds=[.373672-.088962j,.346711-.273915j,.301053-.478277j,.251505-.705148j,.207515-.946845j,.169299-1.19561j,.133252-1.44791j,.092822-1.70384j]

def eq(w,A,a,j,N):
 h=cm.sqrt(1-a*a);p=1j*w*h;d=3-1j*(2*w*(1+h)-2*a)/h
 g=-1-1j*(2*w*(1-h)-2*a)/h;u=d-4;b=(d+g)/2
 v=A+(a*a-8)*w*w+p*(2*u+g-d)+(-1-b)*(b-2)
 x,y,z,v,r,t=d+1,d,4*p-2*u+g-d,u*(4*p-d)-v,2*u-g-1,(u-1)*(u-g)
 c=cm.sqrt(-4*p);b=(-z-2*x+.5)/2
 # cubic term from R expansion
 e=(t+v+y-b+c*c*(-.5+x)+b*b+(z+2*x)*b)/(2*c)
 T=1/math.sqrt(N+1)
 R=1+T*(-c+T*(b+T*e));L=0
 for n in range(N,j,-1):R=-(n*(n+r)+t)/(n*(z-2*n)+v+(n*(n+x)+y)*R)
 for n in range(j):L=-(n*(n+x)+y)/(n*(z-2*n)+v+(n*(n+r)+t)*L)
 F=j*(z-2*j)+v+(j*(j+x)+y)*R+(j*(j+r)+t)*L
 c=w*a;v=4-A-c*c-6*c;M=0
 for n in range(32,0,-1):M=-2*c*n/(n*(n+5-4*c)+v-(2*n*n+12*n+10)*M)
 return F,v-10*M
def root(w,A,a,j,depth=0):
 N=depth or int(max(115,(4/max(.05,cm.sqrt(-4j*w*cm.sqrt(1-a*a)).real))**2))
 for k in range(12):
    f,g=eq(w,A,a,j,N)
    h=1e-7
    f1,g1=eq(w+h,A,a,j,N);f2,g2=eq(w,A+h,a,j,N)
    x,y,z,v=(f1-f)/h,(f2-f)/h,(g1-g)/h,(g2-g)/h
    det=x*v-y*z
    dw=(y*g-f*v)/det;dA=(z*f-x*g)/det
    w+=dw;A+=dA
    if abs(dw)+abs(dA)<1e-10:break
 else:raise ValueError((w,A,a,j))
 f3,g3=eq(w,A,a+h,j,N); f,g=eq(w,A,a,j,N)
 return w,A,((g3-g)*y-(f3-f)*v)/h/det,((f3-f)*z-(g3-g)*x)/h/det,-z/v
def trial(n):
 a=0;w,A,p,q,g=root(seeds[n],4,0,n)
 for k in range(1,151):
    b=1-10**(-k/50);h=b-a
    try:w,A,p,q,g=root(w+p*h,A+q*h,b,n)
    except Exception as e:print('fail',n,e);break
    a=b
    if k in [49,50,100,150]:print(n,a,w)
if __name__=='__main__':
 for n in range(8):trial(n)
