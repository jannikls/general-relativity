"""Independent Acb certification. Run at scratch root with src/operators.json and table.
Use a Cauchy estimate, a different disk/starting index, backward filters on left vectors
and Sylvester minors. No imports from the package."""
import json,re,flint
from flint import acb as C,arb as R,ctx
ctx.threads=1
I=C(0,1)
N=128**2
from verified import checked
ops=checked('operators.json',open('src/operators.json','rb').read())
doc=open('shifts.md').read()
def need(x,*msg):
    if not x: raise ArithmeticError(msg)
def sq(h): return C(R(0,h),R(0,h))
def abc(n,Z,L):
    return ((n+1)*(n+1-Z),-2*(n-Z)*(n+1-Z)+3-L,(n-Z)**2-4)
def init(w,L):
    Z=4*I*w; s=(-Z).sqrt()
    t=R(1)/256+R(0,R(1)/256)
    a,d,b,e,c,f=2-Z,1-Z,4*Z-2,-2*Z**2+2*Z+3-L,-2*Z,Z**2-4
    A=1+(a+d*t**2)*t**2
    z=1-s*t; H=R(1)/4+R(0,R(1)/4)
    U=R(1)/5
    # |center| <= 1-.75t, |A center| <= 1-.70t, |B+A center'| >= 1+.60t
    need(2*s.real-R('1.5')>t*(abs(s)**2-R(9)/16), s)
    need(t*abs(a+d*t*t)<R('0.05'))
    need(s.real-t*abs(b+a*z+(e+d*z)*t*t+A*s*t*H)>R('.60'))
    E=-(2*a+b)*s+a*s**2*t+(f+e*z+d*z*z)*t+A*s*H*z
    need(t*abs(E)+abs(A)*U**2<R('1.30')*U)
    need(abs(A)<R('1.01'),abs(A))
    need(abs(a+d*t*t)<4 and abs(c+f*t*t)<7 and abs(Z)<3 and abs(s)<2)
    need(Z.imag>1 and abs(w)<1)
    return 1-s/128,U/128
def solve(w,L,vec=False):
    Z=4*I*w; z,rho=init(w,L)
    # disks, keeping parameter uncertainty in the Acb part
    ratios=[None]*(N+1)
    for n in range(N-1,-1,-1):
        A,B,G=abc(n,Z,L)
        if vec:ratios[n+1]=z+sq(rho)
        m=z.mid()
        T=B+A*m
        dT=(abs(A)*(rho+z.rad())).upper()
        if n==0:return T+sq(dT),ratios
        need(abs(T)>dT,n,T,dT)
        z=-G/T
        rho=(abs(z)*dT/(abs(T)-dT)).upper()
def prefix(rs):
    x=C(1); err=R(0); y=[x]
    for v in rs:
        a=x*v
        err=(a.rad()+err*abs(v)).upper()
        x=a.mid(); y.append(x+sq(err))
    return y
def apply(pair,w,v,a,b):
    # transpose the truncated lower triangular Toeplitz operator
    res=C(0); norm=R(0)
    for mode,(m,terms) in enumerate(pair):
        if not terms:continue
        co={}
        for i,k,p,q in terms:
            co[i]=co.get(i,C(0))+C(R(p),R(q))*w**k
        norm+=sum(abs(c) for c in co.values())/(v**m)
        left=b[:N]
        for j in range(m):
            y=C(0)
            for i in reversed(range(N)):
                y=(left[i]+3*y)/(v+3)
                left[i]=y
        right=a if mode else [(n+1)*a[n+1] for n in range(N)]
        for i,c in co.items():
            res+=c*sum((x*y for x,y in zip(left[i:],right)),C(0))
    return res+sq(norm*200*N*N*abs(b[-1])) if norm else C(0)
def cross(x,y):return (x.conjugate()*y).imag
def check(l,seed):
    L=l*(l+1); v=L-2
    w=C(*seed).mid()
    outer=R(2)**-30; h=R(2)**-90; r=R(2)**-165
    M=solve(w+sq(outer),L)[0].abs_upper()
    f=solve(w,L)[0]
    slope=(solve(w+h,L)[0]-f)/h
    rem=lambda x:M*(x/outer)**2/(1-x/outer)
    err=rem(h)/h
    need(abs(f)+rem(r)+err*r<abs(slope)*r,l,M,f,err)
    print('pole',l,w,'outer sup',M,'|F|',abs(f),'|secant|',abs(slope),'slope error <=',err,'radius',r,flush=True)
    u=w+sq(r); Z=4*I*u
    F,ratios=solve(u,L,True)
    need(0 in F)
    a=prefix(ratios[1:])
    b=prefix((ratios[n]*n*(n-Z)/((n-Z)**2-4) for n in range(1,N+1)))
    need(max(x.abs_upper() for x in a)<100)
    tail=abs(b[N])*N*N*20000
    der=4*I*sum(b[n]*(-(n+1)*a[n+1]+(4*(n-Z)+2)*a[n]-2*(n-Z)*a[n-1] if n else -a[1]+(2-4*Z)*a[0]) for n in range(N))+sq(tail)
    need(0 not in der and abs(der-slope)<2*err,der,slope)
    print('Fprime',der,'left end',abs(b[N]),'derivative tail <=',tail)
    shifts={}
    for e,par in enumerate(['axial','polar']):
        for j,op in enumerate(['c3','c4','ct4']):
            g=apply(ops[f'{l}{e}{j}'],u,v,a,b)
            if e:g/=u*u+(R(L*v)/12)**2
            y=-g/der
            row=re.findall(r'^\| %d \| %s \| %s \| ([-.0-9]+) \| ([-.0-9]+) \|$'%(l,par,op),doc,re.M)
            need(len(row)==1)
            for part,target in zip((y.real,y.imag),row[0]):
                need(len(target.split('.')[1])==30 and abs(part-R(target))*10**30<R('0.5'),l,e,j,y)
            if e and j==2:need(y==0)
            print('match',l,par,op,y,flush=True)
            shifts[e,j]=y
    a,b,c=cols=[shifts[1,j]-shifts[0,j] for j in range(3)]
    d=cross(b,c); need(0 not in d)
    p,q=cross(c,a)/d,cross(a,b)/d
    need((29<p<30 and 14<q<15) if l==2 else (-6<p<-5 and -5<q<-4))
    print('det & null ratios',d,p,q)
    return cols
for bits in (256,512):
    ctx.prec=bits
    print('python-flint',flint.__version__,flint.__FLINT_VERSION__,'N',N,'bits',bits)
    S=[check(2,('0.373671684418041835793492002977048270185388047100339456914','-0.088962315688935698280460927184522578196984223700160872847')),
       check(3,('0.599443288437490072739493977600524972422190074932526053425','-0.092703047944947603970074106711375357130635340898097023742'))]
    g=flint.arb_mat([[sum((s[i].conjugate()*s[j]).real for s in S) for j in range(3)] for i in range(3)])
    print('Gram det',g.det(),'trace',sum(g[i,i] for i in range(3)))
    for i in range(3):g[i,i]-=2*R('0.071')**2
    minors=[g[0,0],g[0,0]*g[1,1]-g[0,1]**2,g.det()]
    need(all(x>0 for x in minors))
    print('positive leading minors at threshold',minors)
