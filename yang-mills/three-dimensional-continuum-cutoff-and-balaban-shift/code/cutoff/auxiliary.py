"""Independent expression checks for the auxiliary profile and transfer rows."""
from flint import arb,ctx
from pathlib import Path
assert __debug__
ctx.prec=512
S=10**12
pi=arb.pi()
def row(printed,values):
    assert len(printed)==len(values)
    for i,x in zip(printed,values):
        # floor for lower bounds and ceiling for upper bounds
        y=x[0]*S
        if x[1]=='lo':assert i<y<i+1,(i,y)
        else: assert i-1<y<i,(i,y)
def lo(x):return x,'lo'
def hi(x):return x,'hi'
def budget(b):
    B=arb(b)/10000
    gap=arb({43000:148170335774,43535:35253100938}[b])/S
    ref=(-gap).exp()
    x=ref+arb(1)/200
    y=arb(3)/4
    z=arb(1)/20
    # Characteristic polynomial of the symmetric two-block majorant
    t=x+y
    v=(t+(t*t-4*(x*y-z*z)).sqrt())/2
    assert (v*v-t*v+x*y-z*z).contains(0) and v<1
    return B,gap,ref,v
checks=0
for s in Path('records/cutoff.txt').read_text().splitlines():
    lab,*vs=s.split()
    if lab not in ['budget','schedule','radial','infrared']:continue
    nums=list(map(int,vs))
    if lab=='budget':
        b,*vals=nums
        B,gap,ref,v=budget(b)
        row(vals,[hi(ref),hi(v),lo(-v.log()),lo(B*gap/12),lo(-B*v.log()/12)])
    if lab=='schedule':
        b,t,k,q,err,*vals=nums
        B,gap,ref,v=budget(b)
        row(vals,[lo(t*gap/(6*q)),lo(-t*v.log()/(6*q))])
    if lab=='radial':
        n,j,*vals=nums
        p2=(2-2*(2*pi/j).cos())*(arb(j)/24)**2 if j else (pi/12)**2
        m=n/(2*pi)
        energy=288*p2
        lower=2*(m*m*(1-2*pi/(3*energy))+p2).sqrt()
        upper=2*(m*m+p2).sqrt()
        def vacuum(a):return (n*n-1)*(n/(12*energy)-m/2+a/4)
        row(vals,[lo(lower),hi(upper),lo(vacuum(lower)),hi(vacuum(upper))])
    if lab=='infrared':
        n,*vals=nums
        row(vals,[lo(n/pi*(1-1/(3*pi)).sqrt()),hi(n/pi)])
    checks+=1
assert checks==22
print('Auxiliary single-profile and conditional transfer rows checked:',checks)

