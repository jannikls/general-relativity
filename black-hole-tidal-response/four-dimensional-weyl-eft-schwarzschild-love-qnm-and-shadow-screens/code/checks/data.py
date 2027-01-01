"""Published Kerr rows and reference GR frequencies. Exact rational vertices and checks
against the two precisions of the live Arb screen, without flint."""
from fractions import Fraction as R
from itertools import combinations
from decimal import Decimal as D,getcontext
import re,json
getcontext().prec=60
def ck(x,*a):
    if not x:raise ValueError(a)
def d(x):return D(x.numerator)/x.denominator
def balls(line):return [(R(m),R(r)) for m,r in re.findall(r'\[([-0-9.e+]+) \+/- ([-0-9.e+]+)\]',line)]
def check(ball,x,p=1):
    m,r=ball
    ck((m-r)**p<=x<=(m+r)**p,ball,x,p)
def rows(prefix):
    out=[balls(l) for l in open('screens.log') if l.startswith(prefix)]
    ck(len(out)==2,prefix)
    return out
M=R(132712440000000000000,1000*299792458**2)
mass=M*R('62.7')
for row in rows('M_source'):check(row[0],mass)
print('unit km',d(M),'GW km',d(mass))
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def det(a,b,c):return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
def vertices(cols):
    planes=[]
    for row,t in zip(zip(*cols),(R('.04'),R('.10'))):
        planes.extend([(row,t),(tuple(-i for i in row),t)])
    planes.extend([((0,-1,0),R(0)),((0,0,-1),R(0))])
    out=[]
    for tri in combinations(planes,3):
        A,b=zip(*tri)
        u=det(*A)
        if not u:continue
        X=list(zip(*A))
        v=[det(*(X[:i]+[b]+X[i+1:]))/u for i in range(3)]
        if all(dot(a,v)<=t for a,t in planes):out.append(v)
    # A null ray requires antiparallel or zero projected columns
    (a,b,c),(f,g,h)=zip(*cols)
    ck((a*g-f*b)*(a*h-f*c)>0)
    return out
from verified import checked
K=checked('kerr.json',open('src/kerr.json','rb').read())
for line in open('gr_kerr.log').readlines()[1:]:
    spin,wr,wi=re.match(r'(\S+) \(([.0-9]+)(-\S+)j\)',line).groups()
    for side in ['plus','minus']:
        cols=[]; simple=[]
        for j,key in enumerate(['cubic_even','quartic_1','quartic_2']):
            x,y,*_=map(R,K[key+'_'+side+'_2']['rows'][spin])
            a,b=x/R(wr),-y/R(wi)
            cols.append((a,b))
            bound=1/max(abs(a)/R('.04'),abs(b)/R('.10'))
            p=4 if j==0 else 6
            val=1/bound/mass**p
            simple.append(d(val)**(D(1)/p))
            for row in rows('single '+spin+' '+side+' '+key):
                for i,v in enumerate([a,b,bound]):check(row[i],v)
                check(row[3],val,p)
        verts=vertices(cols)
        limits=[max(map(abs,col)) for col in zip(*verts)]
        cone=[]
        for j,p in enumerate([4,6,6]):
            val=1/limits[j]/mass**p;cone.append(d(val)**(D(1)/p))
            for row in rows('cone '+spin+' '+side):
                check(row[j],limits[j]); check(row[j+3],val,p)
        print(spin,side,'vertices',len(verts),'f,tau',[(round(float(a),7),round(float(b),7)) for a,b in cols])
        for key,x in [('single',simple),('cone',cone)]:print(key,*[format(v,'.10f') for v in x])
for name,t,m in [('M87_stars','.18',6600000000),('SgrA_VLTI','.17',4297000),('SgrA_Keck','.14',3951000)]:
    for p,c in [(4,R(20,729)),(6,R(832,19683))]:
        a=R(t)/c
        L=d(1/a)**(D(1)/p)
        print(name,p,'max %.6f scaled %.9f km^-1 %.8e'%(float(a),L,L/d(m*M)))
        for row in rows(name+' p '+str(p)):
            check(row[0],a); check(row[1],1/a,p)
            if name!='M87_stars':check(row[2],1/a/(m*M)**p,p)
        if name=='M87_stars':
            for line in open('joint.log'):
                if line.startswith('M87 central'):check(balls(line)[int(p==6)],1/a/(m*M)**p,p)
for x in ['34.3','35.0','38.7']:
    for row in rows('GWTC-3 published length endpoint km '+x):check(row[0],1/R(x))
    print('GWTC3',x,d(1/R(x)))
print('all single and cone projections, shadow endpoints and reciprocals enclosed at 256/512')
