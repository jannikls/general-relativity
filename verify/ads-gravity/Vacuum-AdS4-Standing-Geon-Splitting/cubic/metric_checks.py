if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Independent Jacobi norms and explicit geon quadratic metric coefficients."""
__author__ = "Jannik Schilling"
from math import factorial, comb
from fractions import Fraction as Q
from pathlib import Path
import json
from ads4_vac_covariant import second,conj,pairs,check

def weight(label):
    l,n,m=map(int,label[1:].split('.'))
    a=int(label[0]=='A')
    m=abs(m)
    w=l+1+2*n+a
    angular=Q(2*factorial(l+m),(2*l+1)*factorial(l-m))
    b=[Q(1)]
    for j in range(1,n+1):
        b.append(b[-1]*Q(2*(j-1-n)*(l+n+a+j),j*(2*j-1+2*a)))
    def moment(p,q):
        # integral sin^(2p) cos^(2q) dx / pi
        return Q(comb(2*p,p)*comb(2*q,q),2*4**(p+q)*comb(p+q,p))
    radial=sum(x*y*moment(l+1,i+j+a) for i,x in enumerate(b) for j,y in enumerate(b))
    spin=Q((l-1)*l*(l+1)*(l+2)*w,2)
    return angular*radial*spin*(Q(4,w*w) if a else 1)

def check_norms():
    modes={}
    for s in Path('tensor.tsv').read_text().splitlines():
        _,i,_,_,_,n,_=s.split()
        if i not in modes: modes[i]=weight(i)
        check(Q(n)==modes[i],'norm mismatch',i)
    print('Independent beta-integral norms',len(modes),'PASS')

def serialize():
    result={}
    for m in (0,2):
        a=('P',2,0,m),1
        for sign,b in [('+',a),('-',conj(a))]:
            h,_=second(a,b)
            g={}
            for i,j in pairs:
                f=h[i][j]
                if f:
                    g[str(i)+str(j)]=[f.a,f.b,f.d,[[*map(int,key),str(x)] for key,x in f.p.terms()]]
            result[f'm={m} +{sign}']=g
    return json.dumps(result,sort_keys=True,separators=(',',':'))+'\n'
if __name__=='__main__':
    check_norms()
    Path('geon_h2.json').write_text(serialize())
    print('Quadratic geon metric PASS')
