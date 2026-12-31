"""Midpoint diagnostic at the proposed double zero in physical coordinates.
This complements, and cannot replace, the interval contraction."""
from independent import C, R, ctx, Path, angular, secant, shoot
ctx.prec=570
r=Path('ep.csv').read_text().strip().split(',')
w,A,a=[C(*r[j:j+2]) for j in (6,8,10)]
for order,T,m in [(160,56,3),(202,72,4)]:
    def evaluate(w,a):
        c=a*w
        b=secant(lambda x:angular(c,x,2*order),4-8*c/3-c*c*R('.75'),'1e-63')
        return shoot(a,w,b,order,T,m)[0],b
    W,b=evaluate(w,a)
    step=R('1e-13')
    l,u=[evaluate(z,a)[0] for z in [w-step,w+step]]
    dw=(u-l)/(2*step)
    C2=(u+l-2*W)/(2*step**2)
    Da=(evaluate(w,a+step)[0]-evaluate(w,a-step)[0])/(2*step)
    k=(-Da/C2).sqrt()
    print('order',order,'angular discrepancy',abs(A-b).str(4),'W',abs(W).str(4),
          'frequency derivative',abs(dw).str(4),'splitting',k.str(14))
    assert abs(A-b)<R('1e-35') and abs(W)<R('1e-32')
    assert abs(dw)<R('1e-17') and abs(k-C('.320193350958','.121248370185'))<R('1e-12')
