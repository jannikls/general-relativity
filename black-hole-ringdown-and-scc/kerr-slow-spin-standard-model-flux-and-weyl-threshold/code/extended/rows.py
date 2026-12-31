"""Exact conversion rebuilt from keyed files. Check each published ledger column."""
from pathlib import Path
from fractions import Fraction as Q
import math,re,ast,collections
from flint import arb as A,ctx
ctx.prec=256
def need(test,*info):
    if not test:raise ArithmeticError(info)
def span(token):
    pair=token.strip('[]').split(' +/- ')
    center=Q(pair[0]); width=Q(pair[1]) if len(pair)>1 else Q(0)
    need(width>=0 and len(pair)<=2,token)
    return center-width,center+width
def rows(p):
    for line in Path(p).read_text().splitlines():
        yield tuple(map(int,line.split()))
M=10**6
charges=[Q('8.805170e-6'),Q('1.5280303e-5')]
cells={}
for c,l,h,g,p,w,a,b in rows('data/rows.txt'):
    key=(c,l,h)
    need(key not in cells and l<h and (g+p+w,g+p+3*w)==(a,b),key)
    cells[key]=(g,p,w)
lean=Path("lean/SMProfile.lean").read_text()
for c,(name,end,count) in enumerate([('direct',3600,52),('translated',530,32)]):
    block=lean.split('def '+name+' : List Cell := ',1)[1].split(']',1)[0]+']'
    table=ast.literal_eval(block)
    need(table==[(l,h,*cells[r,l,h]) for r,l,h in sorted(cells) if r==c],name)
    need(len(table)==count and table[0][0]==0 and table[-1][1]==end and all(a[1]==b[0] for a,b in zip(table,table[1:])),name)
    print(name,len(table),'closed intervals, no gaps')
    for label in ('g','photon','Weyl',0,1,3,5,6):
        vals=[]
        for l,h,g,p,w in table:
            v={'g':g,'photon':p,'Weyl':w}.get(label)
            if v is None:v=g+p+label*w
            # Explicitly compare W^2 for positive claims. Negative field rows
            # are ranked only by their unweighted ordinate in each chart.
            if v<0 or c:wt=M
            else:
                wt=M+3*l*l//2
                need((M+l*l)**3>=wt**2*M)
            vals.append((v*wt,l,h))
        best=min(vals)
        print(name,label,'minimum score',best[0]/M**2,'at',best[1:])
        if label in ('g',0,1,3,5):need(best[0]>={'g':16712,0:746,1:10930,3:5838,5:746}[label]*M)
need(len(cells)==84 and Q(10**6,530**2)<Q(36,10),'seam')
print('overlap',Q(36,10)-Q(10**6,530**2),'in xi')
ledger={}
for line in Path('data/ledger.tsv').read_text().splitlines()[1:]:
    v=tuple(map(int,line.split()))
    need(len(v)==12 and v[:4] not in ledger)
    ledger[v[:4]]=v[4:]
need(len(ledger)==252)
peaks=[Q(0),Q(0)];n=0;rounded=collections.defaultdict(list);slacks=[]
for i,host in enumerate(('arm','linuxA','linuxB')):
 for index,bits in enumerate((256,512)):
  for k,j in enumerate((4,2,1)):
    prefix=Path("logs",host,str(bits)+'.'+str(j))
    lines=Path(str(prefix)+'.exterior').read_text().splitlines()
    z={l.split()[0]:span(l.split(maxsplit=1)[1])[1] for l in lines[1:-1]}
    for c,v in enumerate([z['first_charge'],z['second_charge']+z['translated_t_above_4_within']]):
        need(0<v<charges[c],prefix)
        peaks[c]=max(peaks[c],v)
    found=set()
    for line in Path(str(prefix)+'.cover').read_text().splitlines():
        if not line.startswith("row "):continue
        a=line.split(maxsplit=4)
        key=tuple(map(int,a[1:4])); ck=key+(j,)
        need(key not in found);found.add(key)
        balls=list(map(span,re.findall(r'\[[^]]+\]|[^ \[\]]+',a[4])))
        need(len(balls)==5 and min(x[0] for x in balls[:4])>=0,ck)
        q=charges[key[0]]
        left=balls[0][0]-sum(x[1] for x in balls[1:4])
        net=min(left,balls[-1][0])-q
        micro=math.floor(M*balls[0][0])-sum(math.ceil(M*x[1]) for x in balls[1:4])-math.ceil(M*q)
        ref=cells[key][k]
        rounded[ck].append(micro)
        need(ref==ledger[ck][0]<=micro<=M*net and ledger[ck][2+2*i+index]==math.floor(net*M*M),ck)
        slacks.append((net-Q(ref,M),ck,host,bits))
        n+=1
    need(found==cells.keys(),prefix)
for ck,val in rounded.items():need(min(val)==ledger[ck][1] and len(val)==6)
print("rows",n,"checked exact net and component floors, all ledger columns")
print("smallest raw slack",float(min(slacks)[0]),min(slacks)[1:])
print("exterior log margins",*[float(x-y) for x,y in zip(charges,peaks)])
print("extra micro-units",[(k,min(v)-ledger[k][0]) for k,v in rounded.items() if min(v)!=ledger[k][0]])
# Exterior charges recomputed with the upper incomplete gamma function.
pi=A.pi()
def integral(r,x,n):return (r*x).gamma_upper(n+1)/r**(n+1)
K=A(160); m=(A(1).exp()*4250/(2*pi)).sqrt()
shell=10**10*K**4/((K/2).exp()-16)
p=A(1)/50;c=A(93)/2000
direct=shell+m/(2*pi**2)*(p**2*p.sqrt()/15+8*A(54)**2*A(54).sqrt()/5*integral(2*pi,4,1)/(1-(-8*pi).exp())+48/A(24).sqrt()*(576*c).exp()*integral(48*c,24,2))
r=A(1)/200
def mass(u):
    v=A(1)/u
    return u*(1+8*r*v+2048*v**3).exp()
trans=shell+(r**3/3*(mass(363)/(2*pi)+31*A(-16).exp()*mass(4050))+60*K**3*A(13).exp()/((60*pi).exp()-1)+m*120*576*4/((8*pi).exp()-1))/pi**2
s=A(3)/250
for lo,hi in zip((0,32,64,100,130),(32,64,100,130,160)):
    cap=31*A(-lo//2).exp() if lo else 1/(2*pi)
    density=cap*(s*(2*hi*A(hi).sqrt()+128)+1/(4*s)+s*(64*s+32)**2/2).exp()/(s*pi**2)
    trans+=density*(2*A(16)**3/3*A(-60).exp()+integral(A(128)/5,4,7)/8)
print("independent exterior",direct.str(26),trans.str(26))
need(direct<A('8.805170e-6') and trans<A('1.5280303e-5'))
moment=262*A(700)**6+192*sum((500**6 if i<2 else 64)*math.factorial(i)*4**(i+1) for i in [0,1,9,10])
matching=2*shell+2*10**15*A(-96900).exp()+4*A(10)**(-31)*moment
print('matching',matching.str(25))
need(matching<A('3.641e-11'))
print('PASS')
