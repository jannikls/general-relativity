"""Leading terms of the crossed five-graviton KLT formula at the hard shape.
All brackets lose a factor c_i c_j. For 15 and 51 also divide by z.
"""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
v={1:(1,0),2:(0,1),3:(Q(1,2),1),4:(Q(1,2),-1),5:(1,0)}
c2={1:2,2:2,3:1,4:1,5:Q(3,2)}
sign={i:(-1 if i<=2 else 1) for i in v}
for i in [0,1]:
    for j in [0,1]:
        assert sum(sign[k]*c2[k]*v[k][i]*v[k][j] for k in v)==0
def bracket(i,j):
    if {i,j}=={1,5}:return (1 if i==5 else -1,1)
    return (v[i][0]*v[j][1]-v[i][1]*v[j][0],0)
def term(pairs,cycles):
    n=Q(1);d=Q(1);z=0;r=0
    for i,j in pairs:
        b,k=bracket(i,j)
        n*=sign[i]*sign[j]*c2[i]*c2[j]*b*b
        r+=2*k
    for cycle in cycles:
        assert sorted(cycle)==list('12345')
        n*=bracket(1,3)[0]**4*c2[1]**2*c2[3]**2
        for i,j in zip(cycle,cycle[1:]+cycle[0]):
            b,k=bracket(int(i),int(j))
            d*=b*c2[int(i)]
            z+=k
    assert r==z
    return n/d,-z
a=term([(1,5),(3,4)],['15342','51432'])
b=term([(1,3),(5,4)],['13542','31452'])
assert (a,b)==((Q(16,3),-2),(-Q(16,3),0))
print('PASS hard momentum conservation and the two leading (coefficient, harmonic) pairs',a,b)
assert a[0]*b[0]==-Q(256,9)
print('PASS squared amplitude Fourier coefficient at +2 and -2 is -256/9 in stripped units')
