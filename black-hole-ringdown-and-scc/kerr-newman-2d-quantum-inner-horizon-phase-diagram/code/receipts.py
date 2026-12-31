"""Match statements to kernel output and decimal intervals to exact signs."""
from pathlib import Path
import re
def need(test,item):
    if not test: raise ValueError(item)
def read(name):return Path(name).read_text()
p,c='phase/evidence/','cone/evidence/'
i='independent/data/'
count=0
for mod,num,log in [('Cone',71,'base'),('Scalar',5,'scalar-lean'),('A',24,'lean-AB'),('B',24,'lean-AB'),('Matching',42,'lean-Matching'),('Roots',38,'lean-Roots'),('Bounds',7,'lean-Bounds'),('Bridge',8,'bridge')]:
    primary=mod in ('Cone','Scalar')
    extra=mod=='Bridge'
    src=read(('independent/' if extra else 'phase/formal/' if primary else 'cone/lean/')+mod+'.lean')
    msgs=read((i if extra else p if primary else c)+log+'.log')
    need('error' not in msgs and 'sorry' not in msgs,mod)
    need(not re.search(r'\b(sorry|axiom|admit|native_decide|unsafe)\b',src),mod)
    names=re.findall(r'^theorem (\w+)',src,re.M)
    need(len(set(names))==len(names)==num,mod)
    ns=re.search(r'^namespace (\w+)',src,re.M)[1]
    for name in names:
        need(msgs.count("'"+ns+"."+name+"' depends on axioms: [propext, Classical.choice, Quot.sound]")==1,name)
    if not extra:count+=num
    print(mod,num)
need(count==211,'count')
spans=read(p+'spans').splitlines()
need(len(spans)==34,'spans')
for span in spans:
    name,start,end=span.split()
    need(any(int(start)<=int(n)<=int(end) for n in re.findall(r'Broken.lean:(\d+):\d+: error: unsolved goals',read(p+'broken.log'))),name)
for prefix,source,lines in [(p,'p-negative',[131,194]),(c,'c-negative',[66,84])]:
    diag=read(prefix+source+'.log')
    need(list(map(int,re.findall(r'Independent.lean:(\d+):\d+: error:',diag)))==lines,source)
need('44 accepted controls and 44 target-local rejections' in read(c+'mutation-audit.log'),'twins')
print('211 positive declarations plus eight joint checks. 34 + 44 + 4 altered declarations rejected.')
for tag in ['arm','x86b','x86c']:
    l=read(c+tag+'.log')
    from decimal import Decimal
    bounds=re.findall(r'absolute bound \[([0-9.e+-]+) \+/- ([0-9.e+-]+)\]',l)
    need(len(bounds)==6 and all(Decimal(a)+Decimal(b)<Decimal('1.74e-71') for a,b in bounds),tag)
    for row in read(i+'coeffs').splitlines():
        key,n,*v=row.split()
        N=int(n)-1
        need(N+1==len(v),key)
        for prec,digits in [(256,66),(512,100)]:
            roots=read(i+'roots-'+tag+'.txt').split(str(prec)+' bits\n')[1]
            a,b=map(int,re.search('strict '+key+' '+str(digits)+r' (\d+) (\d+)',roots).groups())
            d=10**digits
            def sign(u):
                return sum(int(z)*u**(2*j)*(d*d-u*u)**(N-j) for j,z in enumerate(v))
            need(b==a+1 and sign(a)<0<sign(b),key)
            line=next(x for x in read(i+'arb.txt').splitlines() if x.startswith(f'{prec} {key} {digits} '))
            need(list(map(Decimal,line.split()[3:5]))==[Decimal('0.'+str(k)) for k in (a,b)],line)
            cut=a//10**(digits-55)
            need(f'BRACKET {key} lambda {cut} {cut+1} / 10^55' in l,key)
    print(tag,'strict signs and ratio bounds verified')
