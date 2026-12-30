"""Small independent checks on the chart and on decimal reporting."""
from flint import arb as R,arb_poly as P,ctx
from pathlib import Path
from proof.exterior import jet
assert __debug__
ctx.prec=480
f=Path(__file__).with_name('proof').joinpath('fields').read_text().splitlines()
def values(i,t):
    b,w=map(int,f[3*i].split())
    u=(t*512-b)/w
    assert abs(u)<1
    return [P(list(map(R,v.split())))(u)+R(0,'1e-72') for v in f[3*i+1:3*i+3]]
for j,u in enumerate(['.61673928503754222786','.61673928503754222788']):
    t=R(u)
    a,n=values(16,t)
    assert (2*j-1)*a>0
    print('reversal',t,a.str(6))
a=R(f[37].split()[0])+R(0,'1e-76')
assert abs(a/R(3).sqrt()-R('.1124394013880983362'))<R('3.31e-20')
def rounding(v,label):
    assert abs(v-R(label))<R('5e-39')
rounding(3*(1+R(f[2].split()[0])+R(0,'1e-76'))/4,'17.80264655551128703823443211355137128606')
lam=R('2.810552548827147555808200835860600700151836568628105')+R(0,'9e-51')
rounding(lam,'2.81055254882714755580820083586060070015')
rounding(1/lam,'0.35580192244308086478778287012628850042')
t=R(370)/128
y=[t,*values(27,t)]
def speed(y):
    t,a,n=y
    return -R(1)/2-3*a/2+2*t*n/3
def step(y,h):
    wide=[v+R(0,'.018') for v in y]
    for j in range(5):
        d=[v[1] for v in jet(wide,1)]
        if not j:assert max(map(abs,d))*h<R('.018')
        wide=[v+R(h/2,h/2)*r for v,r in zip(y,d)]
    t,a,n=wide
    assert speed(wide)>R('.014') and t>1 and 0<a<1 and t*a*a<3 and d[1]>0
    return [P(v+[w[-1]])(h) for v,w in zip(jet(y,19),jet(wide,20))]
lo=R(0);hi=R(0)
for k in range(550):
    old=y
    y=step(y,R(1)/500)
    if old[0]*old[1]<3 and y[0]*y[1]>3:
        L=R(0);U=R(1)/500
        for j in range(15):
            c=(L+U)/2;t,a,n=step(old,c)
            if t*a<3:L=c
            else:
                assert t*a>3
                U=c
        lo,hi=step(old,L)[0],step(old,U)[0]
assert R('3.72986')<lo<hi<R('3.72988')
assert R('.0149')<speed(y)<R('.0151')
print('polar endpoint t bracket',lo.str(14),hi.str(14),'final speed',speed(y).str(10))
