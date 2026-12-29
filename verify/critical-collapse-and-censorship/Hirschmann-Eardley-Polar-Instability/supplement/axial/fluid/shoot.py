from css import *
def bg(y,n,valid=False):
    z,u,s=y
    Z,O=B(0),B(1)
    def inner(a,b):return integrate(centre(z,u,Z,a,b),False,n,Z,valid)
    p=inner(O,Z)
    q=inner(Z,O)
    r=integrate(sonic(s,Z),True,n,Z,valid)
    j=Mat([p[3:],q[3:],[-a for a in r[3:]]]).transpose()
    return Mat(3,1,[a-b for a,b in zip(p[:3],r[:3])]),j
def refine(y,n):
    f,j=bg(y,n)
    print(n,[a.str(8) for a in f.entries()],flush=True)
    return [(a-b).mid() for a,b in zip(y,j.solve(f).entries())]
def mode(y,L,n,valid=False):
    z,u,s=y
    p=integrate(centre(z,u,L,B(0),B(1)),False,n,L,valid)
    q=integrate(sonic(s,L),True,n,L,valid)
    z,b,u=p[:3]
    dz,db,du=rhs(B(5)/8,p[:3],None)
    return Mat([p[3:],q[3:],[dz+(1-L)*z,db+b,du+2*u]]).det()
if __name__=='__main__':
    y=[B('.8086'),B('5.81'),B('.11244')]
    for n in [12,16,22,35,62,92]:
        y=refine(y,n)
        print([a.str(100,radius=False) for a in y],flush=True)
        if n==22:
            for l in ['2.81','2.81055','2.811']:
                print(l,mode(y,B(l),22).str(10),flush=True)
