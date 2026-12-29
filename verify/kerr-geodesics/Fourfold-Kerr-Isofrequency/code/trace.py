"""Numerical continuation at fixed Omega_r and Omega_theta. No certified root inputs."""
if not __debug__: raise RuntimeError("Run without -O")
from hunt_triple import SPIN,TARGET,mp,ps,step,freq,jac,setup,csv
from precise import fold

def follow(a,target,y,end,h):
    while True:
        for i in range(12):
            J=jac(a,y)
            err=(target-freq(a,y))[:2]
            if mp.norm(err)<mp.mpf('1e-27'):break
            M=mp.matrix([[J[j,0],J[j,2]] for j in [0,1]])
            d=mp.lu_solve(M,err)
            y=step(a,y,[d[0],0,d[1]])
        else:raise ArithmeticError('continuation failed')
        p,e,x=y
        gap=p-ps(a,e,x)
        assert gap>0 and 0<x<1
        yield [e,p,x,gap,freq(a,y)[2]-target[2],mp.det(J)]
        if (e-end)*h>=-mp.mpf('1e-40'):break
        M=mp.matrix([[J[j,0],J[j,2]] for j in [0,1]])
        d=mp.lu_solve(M,-h*J[:2,1])
        y=step(a,y,[d[0],h,d[1]])

def run():
    setup(52)
    a=mp.mpf(SPIN)
    target=mp.matrix(list(map(mp.mpf,TARGET)))
    e,x=map(mp.mpf,['.06','.85'])
    s=ps(a,e,x)
    p,w,_=fold(a,e,x,s+mp.mpf('9e-6'))
    assert w>0
    y=mp.matrix([s+(p-s)*mp.mpf('1.02'),e,x])
    rows=list(follow(a,target,y,mp.mpf('.01'),mp.mpf('-.001')))[::-1]
    rows.extend(list(follow(a,target,y,mp.mpf('.10'),mp.mpf('.001')))[1:])
    e,p,x=rows[-1][:3]
    rows.extend(list(follow(a,target,mp.matrix([p,e,x]),mp.mpf('.55'),mp.mpf('.005')))[1:])
    changes=[(v[0],w[0]) for v,w in zip(rows,rows[1:]) if v[4]*w[4]<0]
    assert len(changes)==4
    print('crossings',[(float(v),float(w)) for v,w in changes])
    with open('trace.csv','w') as f:
        wr=csv.writer(f)
        wr.writerow('e p x gap phi_residual det'.split())
        for row in rows:wr.writerow([mp.nstr(v,24) for v in row])
if __name__=='__main__':run()
