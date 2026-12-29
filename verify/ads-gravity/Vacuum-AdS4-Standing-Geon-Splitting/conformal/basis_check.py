if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Independent vacuum and nondegeneracy checks for the standing adjoint waves."""
from probe_check import *
def verify():
    tests=loadfile('tests.dat',0)
    assert set(tests)=={(k,l,r) for k in (3,5) for r in (0,1) for l in range(2,3*k,1 if r else 2)}
    for k in [3,5]:
        for r in [0,1]:
            waves=[scale(t,L(1,j=-k,k=-2*r)) for (j,_,t0),t in tests.items() if j==k and r==t0]
            N=[]
            for h in waves:
                assert not any(ein([h],1)[0][1].values())
                # Restore positive frequency by conjugating T and F.
                pos={key:L(u.a,u.i,u.d,k,2*r)*(-1)**(key.count(0)+key.count(3)) for key,u in h.items()}
                assert not any(ein([pos],1)[0][1].values())
                delta=plus(ein([pos],1,3-Q(1,k))[0][1],scale(ein([pos],1,3+Q(1,k))[0][1],-1))
                row=[avg(pair(test,delta)) for test in waves]
                assert all(not b for a,b in row)
                N.append([a for a,b in row])
            assert all((u>0 if i==j else not u) for i,row in enumerate(N) for j,u in enumerate(row))
            print('frequency',3*k,'m',2*r,'vacuum and positive diagonal kinetic Gram rank',len(N))
if __name__=='__main__':verify()
