from stationary import *
def verify(ok):
    if not ok: raise ArithmeticError
def project(y):
    return np.array([y[k] for k in ('plus','minus','half')])
def gap(v,z):
    a=project(v)
    b=np.array([z[k] for k in ('plus','minus','half')])@np.array([1,1j])
    d=abs(a-b)
    for i in [1,4]: d[:,i]=np.minimum(d[:,i],abs(a+b)[:,i])
    return np.max(d,axis=0)
def ref(name,a,l,m):
    return next(y for u in json.load(open('cert/'+name+'.json')) if u['spin']==a for y in u['modes'] if (y['l'],y['m'])==(l,m))
def check(name,v):
    a,l,m=(v[k] for k in ('a','l','m'))
    d=gap(v,ref(name,a,l,m))
    print(name,a,l,m,'half',v['half'],'plus',v['plus'][0],'cal',v['cal'],'max gap per op',d,'peak KiB',resource.getrusage(0).ru_maxrss)
    verify(max(d)<1e-6 and v['cal']<1e-7)
print('bare',solve(0,2,2,None,168,36)['half'])
data={}
for a in [0,.2629,.2631,.8353,.8355,.8531,.8533,.8538,.8541]:
    # different basis, contour and quadratures from the two surveys, analytic derivatives
    bg=Stationary(a,36,12 if a<.35 else 15,.91)
    y=solve(a,2,2,bg,190,42,.91)
    data[a]=y
    check('grid',y)
    if a==0:
        print('zero charge',bg.dM,bg.dJ,'Gibbs cross-check',charges(0))
        verify(abs(charges(0)[0][0]-1/8)<1.e-10)
    del bg
for l,h,k,ix in [(.2629,.2631,'half',0),(.8531,.8533,'half',0),(.8353,.8355,'plus',0),(.8538,.8541,'plus',1)]:
    p,q=[data[a][k][0] for a in [l,h]]
    f=lambda z:[z.real,z.imag][ix]
    verify(f(p)*f(q)<0)
    t=f(p)/f(p-q)
    print('fresh secants',l,h,p,q,l+t*(h-l),p+t*(q-p))
for name,n,k,t in [('tight',47,21,.72),('tighter',48,21,.76)]:
    bg=Stationary(.99,n,k,t)
    for l,m in [(4,-4),(3,0),(2,-2),(4,3)]:
        y=solve(.99,l,m,bg,530 if m<0 else 340,46,t)
        check(name,y)
    del bg
print("PASS")
