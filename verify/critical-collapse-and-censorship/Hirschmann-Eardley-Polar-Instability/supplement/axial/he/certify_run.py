from certify_css import *
import sys
def mx(v):return max(z.abs_upper() for z in v)
def inf(M):return max(sum(z.abs_upper() for z in row).upper() for row in M.tolist())
def certify(name):
    ctx.dps=146
    mode=name!='background'
    base=[v+box(arb('1e-93')) for v in read('background_root')] if mode else []
    p=read(name+'_root')
    ctx.dps=145
    r=arb('1e-59' if mode else '1e-93')
    R=arb('1e-25')
    def F(q,n=148,rec=None):
        return shoot(base+q,n,True,rec)[len(base):]
    start=time.time()
    records=[]
    f=F(p,211 if not mode else 196,records)
    print(name,'residual',float(mx(f)),time.time()-start)
    assert mx(f)<r
    M=mx(F([v+box(R) for v in p]))
    print('outer',float(M),time.time()-start)
    # Multivariate Cauchy on max-norm ball. Bound the operator variation
    # by 4 M r/(R-r)^2 using independent discs along two directions.
    columns=[]
    for j in range(6):
        linear=mode and j!=0
        h=arb('1e-12' if linear else '1e-43')
        plus=F([v+int(i==j)*h for i,v in enumerate(p)])
        minus=f if linear else F([v-int(i==j)*h for i,v in enumerate(p)])
        err=0 if linear else 2*M*h**2/R**3
        columns.append([(a-b)/((1 if linear else 2)*h)+box(err) for a,b in zip(plus,minus)])
        print(j,float(max(v.rad() for v in columns[-1])),time.time()-start)
    J=matrix(columns)
    A=J.mid().inv().mid()
    Id=acb_mat([[int(i==j) for i in range(6)] for j in range(6)])
    contraction=inf(Id-A*J)+inf(A)*4*M*r/(R-r)**2
    displacement=mx((A*col(f)).entries())
    print('inverse norm',float(inf(A)),'contraction',float(contraction),'displacement/r',float(displacement/r))
    assert contraction+displacement/r<1
    z=p[0]+box(r)
    if name in ('background','real'):
        assert all(v.imag.is_zero() for v in p)
        z=z.real
    print('enclosed',z,'reciprocal',1/z)
    if not mode:
        rec=[]
        F([v+box(r) for v in p],210,rec)
        with open('css_profile.txt','w') as stream:
            for x,h,P,tail in rec:
                print('patch',x.real,h.real,tail[0].str(8),file=stream)
                for q in P:
                    assert sum(a.rad() for a in q.coeffs())+tail[0]<arb('1e-51')
                    for a in q.coeffs():print(a.real.str(70),file=stream)
    print('PASS',name)
if __name__=='__main__':
    for name in sys.argv[1:] or ['background','real','pair']:certify(name)
