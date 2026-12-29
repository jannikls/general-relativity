if not __debug__: raise SystemExit("Unoptimized Python required")
"""Independent rational bounds, tracking growth degree in sqrt(N).
At W record the actual value, and the maximum power in the expanded
positive sum. For N>=W scale by (N/W)^(power/2). RHSs are monomials.
"""
from fractions import Fraction as F
from pathlib import Path
import math,re,sys

W=2**80
class M:
    def __init__(self,x,p=0):
        self.x=F(x)
        self.p=p
        if self.x<0: raise ValueError("negative")
    def __add__(self,y):
        y=wrap(y)
        return M(self.x+y.x,max(self.p,y.p))
    __radd__=__add__
    def __mul__(self,y):
        y=wrap(y)
        return M(self.x*y.x,self.p+y.p)
    __rmul__=__mul__
    def __pow__(self,p):
        return M(self.x**p,self.p*p)
def wrap(t):return t if isinstance(t,M) else M(t)
def exp_bounds(x):
    terms=[F(x)**i/math.factorial(i) for i in range(90)]
    return sum(terms),sum(terms)+terms[-1]*x/(90-x)
# Certified upper bound for log(48/7)
if exp_bounds(F(1926,1000))[0]<=F(48,7):raise ValueError("log")
def audit(root):
    cpp=(root/"certify.cpp").read_text().split("void certificate(){")[1].split("namespace winding")[0]
    labels=re.findall(r'\blt\([^;]+?"([^"]+)"\);',cpp)
    if len(set(labels))!=len(labels) or len(labels)!=60:raise ValueError("labels")
    it=iter((root/'coefficients.txt').read_text().splitlines())
    pol={}
    for hdr in it:
        label,n,k=hdr.split()
        pol[label]=[]
        for _ in range(int(k)):
            a,b,*p=map(int,next(it).split())
            if b<=0 or len(p)!=int(n) or min(p)<0:raise ValueError(hdr)
            pol[label].append((abs(F(a,b)),p))
    if sum(map(len,pol.values()))!=328:raise ValueError("terms")
    def val(k,x):
        return sum(c*math.prod(wrap(y)**d for d,y in zip(p,x,strict=True)) for c,p in pol[k])
    rows=[]
    def test(a,b=1):
        a,b=wrap(a),wrap(b)
        if a.p>b.p or a.x>=b.x:raise ValueError(labels[len(rows)])
        rows.append((a.p,b.p,a.x/b.x))
    N=M(W,2)
    I=M(F(1,W),-2)
    L=1024*I**2
    G=1024
    x=[2*N**2,48,192,224,112,14,16*N,16*N,4*N]
    d,cr,r,s,an,bn=[val(k,x) for k in ['d','Cr','R','S','alpha','beta']]
    iv=2*L**2
    c=(r*iv+cr*L**2)*iv
    h=s*iv**2
    alpha,beta=an*iv,bn*iv
    test(2*d*L**2)
    test(2*cr*L**4)
    test(2*c)
    test(alpha,N)
    test(beta)
    Q=256*N**2+256*(2*N**2+256+alpha)
    j=[256,256,c,h,16*c,16*h,512*c,512*h,16*beta,beta,Q,16*Q]
    E,J,Jp=[val(k,j) for k in ['E','J','Jp']]
    mu=2*(d*iv+J)
    V=256+alpha+2*E
    test(2*J)
    test(Jp)
    test(4*mu)
    test(V,N)
    H=2*(N*h+I*(16*c+8*h*N**2)+16*h+beta*h)
    raw=(36+24*N)*I**3+4*I**2
    err=raw+2*H*(24+raw)
    slope=16*err*(48+err)*L**2*N**4
    test(H)
    test(4*slope)
    test(2*G*I)
    test(10*G*N*L)
    imag=10242*I
    test(imag,10243*I)
    test(4*N+24,5*N)
    test(16+5+8,32)
    test(512*36*2**28,N)
    iz=512*I
    ratio=(53+10*iz)*3*N+276*N
    bulk=(10+2*V*(1+2*N*imag))*iz+mu*imag*(ratio+(2*N+G)*V*iz)
    test(8*bulk)
    test(8*mu*(1+(2*N+G)*imag))
    rt=M(F(1,2**40),-1)
    pot=447*N+(10+V)*23*rt
    test(pot,500*N)
    second=2*pot+512+32*mu
    boundary=slope*(2+2*N*imag*(mu+2))
    test(8*boundary*N*128*rt)
    test(8*boundary*I*(4*N+4*I*second**2))
    sm=F(1,512)*N**2+8*N+20+G**2
    lim=F(129,65536)*N**2
    test(sm,F(1,256)*N**2)
    test(sm,lim)
    test(4+F(3,64)*N,F(1,16)*N)
    test(sm,F(9,4096)*N**2)
    test(F(9,128)*N+8,F(5,64)*N)
    test(45,56)
    lam=F(1,512)*N**2+5*G*N
    test(lam,lim)
    test(F(1,256)*N+16*G,F(1,32)*N)
    test(F(37,4),10)
    test(80*lam,F(169,1024)*N**2)
    test(72*lam,F(49,256)*N**2)
    test(8*93**2,70000)
    test(768,F(1,16)*N)
    pp=(256*N**2+256*lam)*3*I
    b1=2*I*(pp+64*N+1024*lam*I+768)
    b2=2*I*(2048*b1+b1**2)
    defect=4096*b2+10*b2**2
    test(b1,2048)
    test(20*b1+512,F(1,8)*N)
    test(b2,2**26*I)
    test(defect,2**40*I)
    test(768*32,N)
    test(472,3*175*F(93,100))
    test((F(100,186)+F(200,193))*lam,F(3,100)*F(7,4)*F(49,256)*N**2)
    test(12*G+768+10*b2*N,F(1,4096)*N)
    test(3*F(1926,1000)+F(54,100)+F(1,256),7)
    test(exp_bounds(F(14))[1],2**21)
    vol=2**21*8100*defect*4
    test(8*vol)
    test(8*(10*b1+100*b2+2*vol),N)
    ep=val('endpoint',[256]*4+[16*N]*3+[32*N,2*N**2,2,1,1])
    test(24*ep*F(1,2**48)*I**2)
    for k,j,b in [('CW',2,256),('WW',4,256),('VW',4,2**18)]:
        test(j*val(k,[1,1,4,1]),b)
    test(120+16+24+F(360,G),224)
    test(30,G)
    test(6+F(72,G),G)
    test(5*G*N,N**2)
    test(8*N+20+G**2,N**2)
    test(5*G+10,N)
    test(5*exp_bounds(F(1,4))[1],7)
    test(105,210)
    test(exp_bounds(F(3,2))[1],5)
    print("idx  pL  pR   ratio at W   exact C++ label")
    for j,(name,(p,q,cost)) in enumerate(zip(labels,rows,strict=True),1):
        print(f"{j:02} {p:4} {q:3} {float(cost):14.7g}  {name}")
    stronger=F(16,7)*(12*G+768)*I+10*b2
    if stronger.p>0 or stronger.x>=F(1,4096):raise ValueError("stronger remainder")
    print('Full transport remainder with 16/7',float(stronger.x))
    print('Degree and strict rational tests passed. Rows 44, 45, 58, 60 use rational upper bounds.')
if __name__=="__main__":audit(Path(sys.argv[1]))
