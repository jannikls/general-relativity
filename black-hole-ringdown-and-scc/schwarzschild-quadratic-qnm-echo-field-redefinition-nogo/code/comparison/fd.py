# frequency-domain BH benchmark. y=2/r, Chebyshev collocation, python-flint acb arithmetic
import pickle, sympy as sp, sys, time
from flint import acb,arb,acb_mat,ctx,fmpq
ctx.prec=int(sys.argv[2]) if len(sys.argv)>2 else 256
N=int(sys.argv[1]) if len(sys.argv)>1 else 60
t0=time.time(); I=acb(0,1)
xs=[ (arb.cos_pi_fmpq(fmpq(j,N))).mid() for j in range(N+1)]
ys=[(1+x)/2 for x in xs]   # y in [0,1]; y[0]=1 horizon, y[N]=0 scri
c=[arb(2) if j in(0,N) else arb(1) for j in range(N+1)]
D=[[None]*(N+1) for _ in range(N+1)]
for i in range(N+1):
    for j in range(N+1):
        if i!=j: D[i][j]=2*c[i]/c[j]*(-1)**(i+j)/(xs[i]-xs[j])
    D[i][i]=-sum((D[i][j] for j in range(N+1) if j!=i),arb(0))
Dm=acb_mat(D); D2=Dm*Dm
def d(v): 
    o=Dm*acb_mat([[a] for a in v]); return [o[i,0].mid() for i in range(N+1)]
def Vhat(l,y): # V/(y^2 f)
    la=arb((l-1)*(l+2))/2; r=None
    # V=2f(la^2(la+1)r^3+3la^2 r^2+9la r+9)/(r^3(la r+3)^2), r=2/y
    num=la*la*(la+1)*8+3*la*la*4*y+9*la*2*y*y+9*y**3; den=8*(2*la+3*y)**2   # num*y^-3 ; r^3=8y^-3 ; (la r+3)^2=(2la+3y)^2 y^-2
    return 2*num/den
def opmat(l,s):
    A=[[acb(0)]*(N+1) for _ in range(N+1)]
    for i,y in enumerate(ys):
        f=1-y; a2=y*y*f/4; a1=s+y*f/2-y*y/4-2*s*y*y; a0=-2*s*y-4*s*s*(1+y)-Vhat(l,y)
        for j in range(N+1): A[i][j]=a2*D2[i,j]+a1*Dm[i,j]
        A[i][i]+=a0
    return A
def lin(l,w):
    s=-I*w; A=opmat(l,s)
    # normalize h(scri)=1 : replace row at y=1? use overdetermined trick: move column N
    n=N; M=acb_mat([[A[i][j].mid() for j in range(N)] for i in range(1,N+1)]); b=acb_mat([[-A[i][N].mid()] for i in range(1,N+1)])
    x=M.solve(b,algorithm="approx"); g=[x[i,0].mid() for i in range(N)]+[acb(1)]
    res=sum((A[0][j]*g[j] for j in range(N+1)),acb(0)); return g,res
def qnm(l,w):
    w=acb(w)
    for _ in range(12):
        h=acb(arb(10)**(-20)); _,a=lin(l,w); _,b=lin(l,w+h); dw=-(a*h/(b-a)); w=(w+dw).mid()
        if abs(dw)<arb(10)**(-35): break
    return w
Sx,Qr=pickle.load(open('Schi.pkl','rb')); rs,Y=sp.symbols('r Y')
def comp(d_,shift): # returns coefficient functions in y with f factor and y-powers removed: c(r)/(f) * y^shift
    out={}
    for m,e in d_.items():
        nu=[(i,k) for i,k in enumerate(m) if k and i<8]; nw=[(i-7,k) for i,k in enumerate(m) if k and i>=8]
        pw=sum((b+1)*k for b,k in nw)          # W_b = y^{b+1} w_b
        ex=sp.together(sp.sympify(e).subs(rs,2/Y)*Y**pw/(Y**shift*(1-Y)**(1 if shift else 0))); ex=sp.cancel(ex); n,dn=sp.fraction(ex)
        g=lambda q:[(int(mm[0]),fmpq(int(cc.p),int(cc.q))) for mm,cc in sp.Poly(q,Y).terms()]
        out[m]=(g(n),g(dn))
    return out
CS=comp(Sx,2)
def ev(t,y): 
    p=lambda q: sum((y**k*arb(cc) for k,cc in q),arb(0)); return p(t[0])/p(t[1])
def jets(g,s,kmax=4):
    # psi=e^{su}(1-y)^{4s} g ; E=f d/dy-4s
    o={0:g}; E=lambda v:[(1-y)*b-4*s*a for y,a,b in zip(ys,v,d(v))]
    u=g
    for k in range(1,kmax): Eu=E(u); u=[(s*a+y*y/4*b).mid() for y,a,b in zip(ys,u,Eu)]; o[k]=u
    w=[(-e/4).mid() for e in E(g)]; o[8]=w                      # W1=y^2 w1, w1=-(1/4)E g
    for b in range(1,kmax-1):
        Ew=E(w); w=[(-((b+1)*(1-y)*a+y*e)/4).mid() for y,a,e in zip(ys,w,Ew)]; o[8+b]=w
    return o
def srcQ(C,j1,j2):
    S=[acb(0)]*(N+1)
    for m,t in C.items():
        ix=[i for i,k in enumerate(m) for _ in range(k)]
        for i,y in enumerate(ys): S[i]+=ev(t,y)*(j1[ix[0]][i]*j2[ix[1]][i]+j1[ix[1]][i]*j2[ix[0]][i])/2
    return S
def quad(w1,g1,w2,g2):
    s1,s2=-I*w1,-I*w2; S=srcQ(CS,jets(g1,s1),jets(g2,s2)); A=opmat(4,s1+s2)
    x=acb_mat([[a.mid() for a in rw] for rw in A]).solve(acb_mat([[a.mid()] for a in S]),algorithm="approx"); return [x[i,0].mid() for i in range(N+1)],S
def smap(a,b): return arb(11)/120*(a+b)+a*b/1080-(a+b)**2/45-a*b*(a+b)/1620+a*b/(a+b)/180
import math
n2sq=arb(15)/(32*arb.pi()); n4=arb(3)/16*(arb(35)/(2*arb.pi())).sqrt(); cn=arb(360).sqrt()/12*n2sq/n4
if __name__=='__main__':
    w0=qnm(2,acb(0.373671684,-0.088962316)); w1=qnm(2,acb(0.346710997,-0.273914875)); w44=qnm(4,acb(0.80917838,-0.09416396))
    print('w220',w0.str(30)); print('w221',w1.str(30)); print('w440',w44.str(30))
    g0,_=lin(2,w0); g1,_=lin(2,w1)
    for nm,(wa,ga,wb,gb,mult) in {'220x220':(w0,g0,w0,g0,1),'220x221':(w0,g0,w1,g1,2),'221x221':(w1,g1,w1,g1,1)}.items():
        h,S=quad(wa,ga,wb,gb); a,b=-I*wa,-I*wb
        R=(h[N]+smap(a,b))*cn*mult
        print(nm,'chi_scri',h[N].str(15),'chi_hor/(psi_hor^2)',(h[0]/(ga[0]*gb[0])).str(12),'\n   R_strain =',R.str(18),'|R|',abs(R).str(15),'arg',R.arg().str(12))
    print('psi_hor (scri=1)',g0[0].str(20)); print('time',time.time()-t0)
