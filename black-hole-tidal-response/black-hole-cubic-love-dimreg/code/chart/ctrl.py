"""negative controls: U(1) sum rule after deleting one ingredient of the E^2B^2 formula"""
import random,closed
from closed import *
random.seed(9);cf=[]
while len(cf)<40:
    l=[random.randint(2,4) for _ in range(4)]
    if sum(l)%2: continue
    m=[random.randint(-a,a) for a in l[:3]]
    if abs(sum(m))<=l[3]: cf.append(list(zip(l,m+[-sum(m)])))
def test(): 
    closed.memo.clear();bad=0
    for q in cf:
        a,b,c,d=[Lg(*x) for x in q];bad+=EEEE(a,b,c,d)!=EEBB(a,b,c,d)+EEBB(a,c,b,d)+EEBB(a,d,b,c)
    return bad
print('intact:',test(),'of 40 violate')
s=closed.ax_new;closed.ax_new=lambda *a:fmpq(0);print('axial shift exchange deleted:',test());closed.ax_new=s
s=closed.t_channel;closed.t_channel=lambda *a:s(*a)*fmpq(99,100);print('s-exchange scaled by 0.99:',test());closed.t_channel=s
s=closed.H2;closed.H2=lambda a,b,L:s(a,b,L)*fmpq(99,100);print('H2 scaled by 0.99 (both formulas):',test())
