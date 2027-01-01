if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from reconstruct import laws,Q
import math
data=laws()
def val(a,name):
    f,g=data[name]
    return [sum(float(v)*a**(2*i) for i,v in enumerate(p.coeffs())) for p in (f,g)]
worst=[0]*3
print('25 points: d alpha ; signed residual ratios mean pole equator')
for line in open('qrscan.log'):
    fields=line.split()
    if fields[0] in ('env','high','map'):
        kind=fields[0]
        d,a,l,L,m,n,x,p,K,dev,avg,pole,eq,magic=map(float,fields[1:])
        ratios=[]
        for j,(name,actual) in enumerate(zip(['mean','pole','equator'],[avg,pole,eq])):
            f,g=val(a,name)
            r=(actual-f-g*d)/(d*d*(1-math.log(d)))
            ratios.append(r)
            if kind=='env':worst[j]=max(worst[j],abs(r))
        if kind=='env' or (kind=='high' and a==1.07):print(kind,d,a,int(L),*['%.6f'%r for r in ratios])
        if kind=='map' and l==.69:
            f,g=val(a,'pole')
            print('rate',d,L,'observed',(pole-f)/d,'target',g)
        if kind=='map' and l==.73 and d<=.005:print('edge',d,ratios[1])
    if fields[0]=='root':
        d=float(fields[1]);name=fields[2]
        a=float(fields[4]);l=float(fields[5])
        dct={v.split()[1]:int(v.split()[3])/10**55 for v in open('linux2-arb.log') if v.startswith('floor55') and v.split()[2]=='alpha'}
        speed={v.split()[1]:int(v.split()[3])/10**55 for v in open('linux2-arb.log') if v.startswith('floor55') and v.split()[2]=='dalpha'}
        print('root discrepancy',d,name,a-(dct[name]+speed[name]*d))
print('maxima',worst)
for l in [.65,.69,.73]:
    a=l/math.sqrt(1-l*l)
    print('ray',l,a,*(val(a,name) for name in ['mean','pole','equator']))
print('alpha .98 maps to',.98/math.hypot(.98,1))
for row in open('stress.log'):
    p=row.split()
    if p[0]=='sum' and float(p[2])==1.07:
        d=float(p[1]);f,g=val(1.07,'pole')
        print('high-tail',p[7],abs((float(p[12])-f-g*d)/(d*d*(1-math.log(d)))))
