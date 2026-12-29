"""Independent interval and panel checks, plus numerical comparisons."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
from pathlib import Path
from decimal import Decimal as D,getcontext
from fractions import Fraction as Q
import re,zlib,json
root=Path(__file__).resolve().parent
R=root
getcontext().prec=75
def test(condition,msg):
    if not condition:raise ValueError(msg)
# Different polynomial construction: differentiate rational terms before shifting.
# U^5 d(V/lambda)/dr = (D'U-2DU')U^2 + [(D'P+DP')U-4DPU']/lambda
#                        -2 h U' U^3 + 2 v U' U^2  (h,v divided by L)
class I:
    def __init__(self,a,b=None):self.a=Q(a);self.b=Q(a if b is None else b)
    def __add__(self,o):return I(self.a+o.a,self.b+o.b)
    def __mul__(self,o):
        t=[x*y for x in (self.a,self.b) for y in (o.a,o.b)]
        return I(min(t),max(t))
def add(*p):
    return [sum((q[i] for q in p if i<len(q)),I(0)) for i in range(max(map(len,p)))]
def mul(*p):
    a=[I(1)]
    for q in p:
        if type(q)==int:q=[I(q)]
        if isinstance(q,I):q=[q]
        b=[I(0)]*(len(q)+len(a)-1)
        for i,v in enumerate(a):
            for j,w in enumerate(q):b[i+j]=b[i+j]+v*w
        a=b
    return a
def der(p):return [I(i)*x for i,x in enumerate(p) if i]
z=I(0,'.0001')
r=[I('1.9999',2),I(1)]
U=add(mul(r,r),[z])
delta=add(U,mul(-2,r))
P=add(mul(2,r,r,r),mul(z,r,r),mul(-4,z,r),[z*z])
B=add(mul(der(delta),U,U,U),mul(-2,delta,der(U),U,U),
      mul(I(0,Q(1,1024)/Q('.998')),add(mul(der(delta),P,U),mul(delta,der(P),U),mul(-4,delta,P,der(U)))),
      mul(-2,I(-Q('.0008')/Q('.998'),Q('.0008')/Q('.998')),der(U),U,U,U),
      mul(2,I(0,Q('.0001')/Q('.998')),der(U),U,U))
test(len(B)==8 and all(x.a>0 if i<=2 else x.b<0 for i,x in enumerate(B)),'Kerr signs')
print('Kerr sign polynomial after multiplying by U^5/lambda, exact fractional arithmetic')
for i,c in enumerate(B):print(i,'%.9g %.9g'%(float(c.a),float(c.b)))
pi=D('3.1415926535897932384626433832795028841971693993751058209749445923078164')
T=1/(8*pi)
width=D('3.75')+2*D(16).ln()
test((1-D(1)/4096)/54-D('.08')**2>D('.109')**2 and width*D('.109')>1 and 8*T<D(250)*D('.036')**2 and D('.08')/T>2,'slab')
test(D('.998')*D('.999')/54-D('.08251')**2>D('.107')**2 and width*D('.999')*D('.107')>D('.99') and D('.07749')/T>D('1.94'),'cone')
test(1/(200*D('1.9999'))<D('.00251') and 8*D('.08')*D('.08251')*D('-62.08').exp()/D('.035')**2<D('.01') and 9*D('.08')*(D('.08251')+T/32)/D('.035')**2<100,'signed transfer')
for a,k in [('-2',9),('-1.94',5)]:
    ratio=D(a).exp()*(D(33)/32)**k
    test(ratio<D('.2'),'ratio')
    print('geometric ratio',k,'%.10f'%ratio)
a=D('.999')
p=1+(1-a*a).sqrt()
d=2*(p-1)
def band(j,b,n):
    if j or n<=40:
        lo=D('2.5')/(2**n)
        return lo,lo*2
    sync=b*a/(4*p)
    if n<=43:return sync+(D(0) if n==41 else D(2)**(n-42)/100),sync+D(2)**(n-41)/100
    return max(sync*D('.35'),sync-D(2)**(n-44)/100),sync-(0 if n==44 else D(2)**(n-45)/100)
def boxes(s):
    return [(D(i).scaleb(-int(n)),D(j).scaleb(-int(n))) for i,j,n in re.findall(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)]
def rowkey(s):return tuple(map(int,s.split()[1:4]))
lines=(R/'enclosures.txt').read_text().splitlines()
ir={tuple(map(int,s.split()[1:3])):int(s.split()[3]) for s in lines if s.startswith('ir ')}
tails=[tuple(map(int,s.split()[1:3])) for s in lines if s.split()[0] in ('shell','ir')]
test(len(tails)==125 and set(tails)=={(j,b) for j in (0,1,2,4) for b in range(j,64,2)},'tails')
test(set(ir)=={jb for jb in tails if jb[1]<24},'IR')
integer={(j,b,n) for (j,b),e in ir.items() for n in range(1,e+1)}
keys=[rowkey(s) for s in lines if s.startswith('integral ')]
rot=set(keys)-integer
test(len(integer)==492 and len(keys)==len(set(keys))==581 and len(rot)==89,'counts')
for m in range(1,9):
    spans=sorted(band(*t) for t in rot if t[:2]==(0,2*m))
    mu=m*a/(2*p)
    test(spans[0][0]==D('.35')*mu and spans[-1][1]==mu+D('.04') and all(x[1]==y[0] for x,y in zip(spans,spans[1:])),'Kerr coverage')
mins=[[],[]]
for t in keys:
    j,b,n=t
    l=D(b)/2
    h=D(j)/2
    lo,hi=band(*t)
    rho=D(3 if t in rot else 4)
    Y=(hi-lo)*(rho+1/rho)/4
    c=(hi+lo)/2
    W=c+Y
    test(c>Y and hi>lo>0,'ellipse')
    if t in rot:
        mu=a*l/(2*p)
        test(W**2<2*l+3 and (Y<d/(8*p) or 4*Y<3*abs(c-mu)),'poles')
        L=l*(l+1)+2*W*W+2*l*W
        cap=L.sqrt()+1
        test(L+2*p*W<=cap**2,'growth constant')
        P1=2+4*p*W
        H=L+2*p*W
        ratio=(1+P1/128+H/16384+(2*W/128+2*W/16384)*d/10)/5
        margin=81-(4+4*W+4*p*(abs(c-mu)+Y)*W/42)-(L+2*(1+W+a*l)*W/42+2*W**2/42**2)/80
    else:
        L=abs(l*(l+1)-h*(h-1))+W/4
        V=abs(l*(l+1)-h*(h+1))+W/4
        cap=l+h+1
        test(V<=cap**2,'growth constant')
        P1=2*(1+h)+8*W
        H=V+2*(4*h+2)*W
        ratio=(1+P1/128+H/16384+(2*W/128+(4*h+2)*W/16384)/16)/16
        margin=81-(2*abs(1-h)+2*abs(1-2*h)+4*Y+1)-(L+2*abs(1-2*h)*(abs(1-h)+D(1)/16)*W/42)/80
    test(cap<=14 and ratio<D('.5') and margin>1,'majorant')
    mins[int(t in rot)].append((W,cap,ratio,margin))
for m in mins:
    print('panels',len(m),'max W, scale, initial ratio and min Volterra margin',*['%.10g'%op(col) for op,col in zip([max,max,max,min],zip(*m))])
# Blind modes versus stored polynomials. Here we compare central values only.
blind={tuple(t):list(map(D,s.split())) for t,s,dt in map(json.loads,(root/'evidence/blind.jsonl').read_text().splitlines())}
raw=zlib.decompress((R/'panels.zlib').read_bytes()).decode().splitlines()
starts={rowkey(s):i for i,s in enumerate(raw) if s.startswith('panel ')}
test(set(starts)==set(keys),'panel labels')
for idx,key in enumerate([(0,0,4),(1,1,4),(2,2,4),(4,4,4),(0,2,47)]):
    pos=starts[key]+1
    count=int(raw[pos].split()[2])
    w=D('.4' if idx==4 else '.2')
    l,r=band(*key)
    t=(2*w-l-r)/(r-l)
    test(-1<t<1,'probe location')
    prev,cur=D(1),t
    reJ=imJ=D(0)
    for i,line in enumerate(raw[pos+1:pos+count+1]):
        re0,im0=map(D,line.split())
        reJ+=prev*re0
        imJ+=prev*im0
        prev,cur=cur,2*t*cur-prev
    k=4*w
    N=[4,(1+4*k*k)/(4*w*w),k*(1+k*k)/w**3,k*(4+k*k)*(1+k*k)/w**5,(2*p*w-a)/w][idx]
    gamma=N*w**(key[0]+key[1]+2)*10**64/(reJ**2+imJ**2)
    errs=[abs(gamma/blind[i,-2,0][idx]-1) for i in (0,1)]
    test(max(errs)<D('1e-22'),'single mode')
    print('central Gamma',key,'%.5e'%max(errs),'max relative difference')
# Check the higher precision post-seal solve without assigning certified error to it.
post=json.loads((root/'evidence/refine.json').read_text())['rows']
test(len(post)==48 and {tuple(t) for t,y in post}=={(j,k) for j in (0,1,2,4) for k in range(12)},'refinement')
cert={s.split()[0]:boxes(s) for s in (R/'certificates.txt').read_text().splitlines()}
def inside(name,i,v):
    x,y=cert[name][i]
    test(x<=v<=y,(name,i,x,v,y))
tot=[]
for j in (0,1,2,4):
    f,h,g=[sum(D(row[i]) for (s,k),row in post if s==j) for i in range(3)]
    for i,v in [(0,f),(1,h),(4,g)]:inside('species'+str(j),i,v)
    tot.append((f,h,g))
    print('refined',j,f,h,g)
for n,name in [(0,'photon_graviton'),(3,'light')]:
    f,H,g=[n*x+y+z for x,y,z in zip(*tot[1:])]
    b=H/(H+8*pi*f)
    page=1-b*b.sqrt()
    inside(name,3,page)
    print(name,format(page,'.23f'))
    if n:
        balance=(g-2*f)/(2*tot[0][0]-tot[0][2])
        inside('balance',0,balance)
        print('Nlin',format(balance,'.16f'))
print('PASS independent checks')
