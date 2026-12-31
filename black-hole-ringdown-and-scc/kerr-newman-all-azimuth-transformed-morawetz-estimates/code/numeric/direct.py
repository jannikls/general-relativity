"""Independent differentiation at physical points. Diagnostics only.
Run in fresh numbered worker scratch beside both C++ sources and cover.cpp."""
import mpmath as mp
import random,subprocess
from pathlib import Path
mp.mp.dps=75
def make(cpp):
    subprocess.run(['g++','-std=c++17','-O2','-pthread',cpp+'.cpp','-lflint','-lmpfr','-lgmp','-o',cpp],check=True)
s=Path('certify.cpp').read_text()
s=s[:s.index('struct Row')].replace('Margins test(Box cell,int branch){','Margins test(Box cell,int branch,B z,B D,B l,B n){')
s=s[:s.index('    array<B,4> val;')]+ '    B d=1-z,q=1-D;\n'+s[s.index('    B e=8/'):]
s=s.replace('    return {large-', '''    for(auto val:{c0,dc0,c,dc,G.v,mu,Jb,base+ (branch==2?sq(t)*(G.v.ab()-G.v)/2:B(0))}){
        arb_printn(val.t,58,ARB_STR_NO_RADIUS);puts("");
    }
    return {large-''')
s+='''
int main(){
    prec=512;gammaB=rat(1,32);bump=2;invL=rat(1,128);
    int h,i,j,b;while(cin>>h>>i>>j>>b){
        B x=rat(h,65536),D=rat(i,65536),ka=rat(j,65536)*D;
        B z=x/(x+2),l=D*(x+2)/(2+D*x),n=ka*x*(x+2)/(ka*x*x+2*(1+D)*x+4);
        test(Box{},b,z,D,l,n);
    }
}
'''
Path('point.cpp').write_text(s)
make('point')
rand=random.Random(9264)
cases=[]
for i in range(160):
    m=rand.choice([rand.randrange(1,65536),rand.randrange(1,2**30),rand.randrange(65536,655360)])
    D=rand.choice([rand.randint(1,65536),1,65536])
    k=rand.choice([rand.randint(1,65536),0,1,65536])
    cases.append((m,D,k,2 if m*m*D*k>=4*65536**4 and i%3 else 0))
data=subprocess.run(['./point'],input=''.join('%d %d %d %d\n'%v for v in cases),text=True,capture_output=True,check=True)
rows=data.stdout.splitlines()
if len(rows)!=8*len(cases) or any(len(row.split())!=1 or not mp.isfinite(mp.mpf(row)) for row in rows):
    raise ValueError('incomplete or nonfinite point response')
vals=iter(map(mp.mpf,rows))
def dot(g,t):return t*mp.diff(g,t)
def functions(D,ka):
    q=1-D;e=8/(3+mp.sqrt(9+16*q))
    def R(x):return ka*x*x+2*(1+D)*x+4
    def U(x):return x/(x+2)
    def T(x):return 2+D*x
    def rho(x):return dot(R,x)/R(x)
    def n(x):return U(x)/2+rho(x)/4
    def ps(x):return (2*D**2*x**3+7*D*x*x+(3-D)**2*x-4*D)/(x+2)/T(x)**2
    def c0(x):return 2-q*e/T(x)+ps(x)+(1+x/4)/(x+2)
    def v(x):return dot(n,x)+n(x)**2-rho(x)*n(x)/2+U(x)*(2-q*e/T(x)+ps(x))
    def b(x):return U(x)*(e-2/T(x))
    return q,e,R,U,T,rho,c0,v,b
errs=[0]*8
for m,i,j,p in cases:
    x,D,k=[mp.mpf(v)/65536 for v in (m,i,j)]
    q,e,R,U,T,rho,c0,v,b=functions(D,D*k)
    def c(x):return v(x)/U(x)
    def f(x):return (2*U(x)-1)*(1+D*x/T(x)/32)
    def H(x):return -(2*U(x)-1)**2*D*x/(32*T(x)**2)+2*U(x)*(1-U(x))**2
    def tau(t):return R(t)/t*x/R(x) if p else 1
    def g(t):return tau(t)*(dot(f,t)+H(t))/mp.sqrt(R(t))
    def gs(t):return dot(g,t)/mp.sqrt(R(t))
    def drift(v):return (-f(x)*R(x)*dot(lambda t:v(t)/R(t),x)+(H(x)-f(x)*dot(tau,x))*v(x))/U(x)
    expected=[c0(x),dot(c0,x),c(x),dot(c,x),g(x)*mp.sqrt(R(x))/U(x),drift(U),drift(b),drift(v)-R(x)*dot(gs,x)/2/U(x)]
    for h,vv in enumerate(expected):
        error=abs(next(vals)-vv)/(1+abs(vv))
        if not error<mp.mpf('1e-49'):raise ValueError((m,i,j,p,h,error))
        errs[h]=max(errs[h],error)
if next(vals,None)!=None:raise ValueError('extra output')
print('direct derivatives',len(cases),'outer',sum(v[3]==2 for v in cases),'maximum scaled errors',*[mp.nstr(v,6) for v in errs])
D=mp.mpf(255)/256;ka=mp.mpf(2)**-50;x=mp.mpf(65536);a=mp.sqrt(D-ka)
q,e,R,U,T,rho,c0,v,b=functions(D,ka)
r=mp.findroot(lambda x:ka*x**3+(1+D+ka)*x*x-4,mp.mpf('1.5'))
A=q*(1-ka/D)/2
def Z(x):return (x-r)/(x+r)
def G(x):return A/(2+D*Z(x)*(x-r))
def f(x):return Z(x)*(1+Z(x)/5)*(1+A/2-G(x))
def H(x):return f(x)*dot(G,x)+mp.mpf(3)/5*a*a*12*r*x/(x+2*r)/(x+8*r)
def g(t):return (dot(f,t)+H(t))/mp.sqrt(R(t))
def gs(t):return dot(g,t)/mp.sqrt(R(t))
def trial(om):
    w=a*om
    C=(2*q*e-1-q)/D
    moment=lambda k:mp.quad(lambda u:(1-u)**2*u**k,[-1,1])*3/8
    th=-2*w+(3+C)*w*moment(1)+w**2*(1-moment(2))
    charge=-(3+q*e)/2-2*q*w*moment(1)/D
    def V(t):return (v(t)+th*U(t)+b(t)*charge+2*w*t)/R(t)
    return R(x)*(-f(x)*dot(V,x)-dot(gs,x)/2+H(x)*(V(x)-om**2))
bulk=trial(mp.mpf('0.499'))
root=mp.findroot(trial,(mp.mpf('.48'),mp.mpf('.5')))
print('trial',mp.nstr(bulk,50),'first positive root',mp.nstr(root,50))
if abs(bulk+mp.mpf('0.1649863019959525498507933720'))>mp.mpf('1e-27'):raise ValueError('trial')
if abs(root-mp.mpf('.4924510393905507025288028364'))>mp.mpf('1e-27'):raise ValueError('root')
print('PASS independent radial checks')

