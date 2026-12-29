"""Referee calculation. Run with python3 -B verify_4orbits.py after sh build.sh."""
import csv, subprocess, concurrent.futures
from fractions import Fraction as Rat
from mpmath import mp as m
if not __debug__: raise RuntimeError("Enable assertions")
def R(a,E,L,Q,r):
    return (E*(r*r+a*a)-a*L)**2-(r*r-2*r+a*a)*(r*r+(L-a*E)**2+Q)

def solve(a,p,e,x):
    # Radial equations divided by -R(0,0), ratio k=ell/E.
    A,B=p/(1-e),p/(1+e)
    z=1-x*x
    def coeff(r,k):
        return R(a,1,x*k,z*k*k,r)/((r*r-2*r+a*a)*(r*r+a*a*z))+1
    def diff(k):return coeff(A,k)-coeff(B,k)
    c=diff(0)
    b=(diff(1)-diff(-1))/2
    d=diff(1)-b-c
    choices=[(-b+j*m.sqrt(b*b-4*d*c))/(2*d) for j in (1,-1)]
    k=min(k for k in choices if k>0)
    E=1/m.sqrt(coeff(A,k))
    L=x*k*E
    Q=z*((k*E)**2+a*a*(1-E**2))
    # Divide quartic twice and solve remaining monic quadratic
    seq=[E*E-1,2,-a*a*(1-E*E)-L*L-Q,2*((L-a*E)**2+Q),-a*a*Q]
    for root in A,B:
        for i in range(1,len(seq)):seq[i]+=root*seq[i-1]
        seq.pop()
    f,g,h=seq
    C,D=[(-g+j*m.sqrt(g*g-4*f*h))/(2*f) for j in (-1,1)]
    return E,L,Q,A,B,C,D

def carlson(a,orbit):
    E,L,Q,A,B,C,D=orbit
    b=1-E*E
    W=(Q+L*L+a*a*b+m.sqrt((Q+L*L+a*a*b)**2-4*a*a*b*Q))/2
    z=Q/W
    v=a*a*b*z/W
    # r = D + (A-D)/(1-n sin^2), negative characteristic
    n=(B-A)/(B-D)
    k=n*(D-C)/(A-C)
    def K(t):return m.elliprf(0,1-t,1)
    def U(t,j):return 1+j*m.elliprj(0,1-t,1,1-j)/(3*K(t))
    ur=m.pi*m.sqrt(b*(A-C)*(B-D))/(2*K(k))
    ut=m.pi*m.sqrt(W)/(2*K(v))
    polar=L*U(v,z)
    cos2=z*m.elliprd(0,1-v,1)/(3*K(v))
    first=U(k,n)
    second=first+n*m.diff(lambda j:U(k,j),n)
    r=D+(A-D)*first
    rr=2*D*r-D**2+(A-D)**2*second
    def pole(q):
        j=n*(D-q)/(A-q)
        return (1-(A-D)*U(k,j)/(A-q))/(D-q)
    h=m.sqrt(1-a*a)
    i0=(pole(1+h)-pole(1-h))/(2*h)
    i1=i0+(pole(1+h)+pole(1-h))/2
    i2=1+2*i1-a*a*i0
    drag=a*(2*E*i1-a*L*i0)
    gamma=E*(rr+2*r+a*a*cos2)+4*E*i2-2*a*L*i1
    ups=(ur,ut,polar+drag)
    return tuple(i/gamma for i in ups),ups,gamma,polar,drag

def exact_brackets(row):
    # exact decimal rationals. A quartic can have at most 4 zeros.
    a=Rat('0.99999')
    E,L,Q=[Rat(row[k]) for k in ['E','L','Q']]
    eps=Rat('1e-125')
    last=Rat(100)
    for k,j in zip(['ra','rp','r3','r4'],[1,-1,1,-1]):
        t=Rat(row[k])
        assert t+eps<last and t-eps>0
        assert j*R(a,E,L,Q,t-eps)>0>j*R(a,E,L,Q,t+eps)
        last=t-eps
    assert (Rat(row['r3'])-eps-1)**2>1-a*a and Rat(row['r3'])>1+eps

def err(a,b):return max(abs(x/y-1) for x,y in zip(a,b,strict=True))
def log(*vals):print(*(m.nstr(v,18) for v in vals),flush=True)
def integrate(args):
    i,a,c,res,h=args
    raw=' '.join(map(str,[a,*c[:4],h]))
    vals=subprocess.check_output(['./bl'],text=True,input=raw+'\n')
    return args,vals
def check_ode(result):
    (i,a,c,res,h),vals=result
    half,quarter,G,P,B,drift,acc=map(m.mpf,vals.split())
    us=(m.pi/half,m.pi/(2*quarter),P)
    omega=tuple(u/G for u in us)
    discrepancy=err([*omega,*us,G,B],[*res[0],*res[1],res[2],c[4]])
    print('ODE',i,h,'half,quarter,G,P,B,drift,acc',vals.strip())
    print('Omega',*(m.nstr(w,72) for w in omega))
    log('worst relative',discrepancy,'vs target',err(omega,target),'drift',drift,'gap',B-c[5])
    assert max(discrepancy,err(omega,target))<m.mpf('7e-62') and drift<m.mpf('4e-76') and acc>0 and B>c[5]
    return [i,h,m.nstr(discrepancy,35),m.nstr(err(omega,target),35),m.nstr(drift,35)]

# Transcribed from arXiv:1301.3918 p.9 Table II
wbs="""3.615857065600587178089905 .068206017767752935160626 1.953894865146840010777339 .009040307723329 .1162029753375
3.485515854 .01201 1.8378366992075975844562 .009040307723329 .1162029753375
3.572207717388546694585166 .0388932801825514054684027 1.943740959072074359824863 .006051252001160 .1162584817374
4.3523435765502772064368261758 .2730009 2.3444136677413832042020276247 .006051252001160 .1162584817374
3.80671950837597698109947211 .105336584613486946768869507 2.11092907046831122994268532 .005364669707792 .1163492371285
4.477551959004760003175297459526 .3 2.395463898362217344327765579750 .005364669707792 .1163492371285"""
def benchmark():
    a=m.mpf('.7')
    for i,line in enumerate(wbs.splitlines()):
        p,e,angle,r,t=map(m.mpf,line.split())
        o=carlson(a,solve(a,p,e,m.sin(angle)))[0]
        ref=r,t,m.mpf('.14')
        log('WBS',i+1,*o,'rel',err(o,ref))
        assert all(abs(w-z)<tol for w,z,tol in zip(o,ref,map(m.mpf,('5e-16','5e-14','5e-14'))))
        if i%2:assert err(o,prev)<m.mpf('1e-13')
        prev=o

if __name__=='__main__':
    m.dps=192
    a=m.mpf('.99999')
    target=list(map(m.mpf,['.002699949069','.122881800387','.397185344945']))
    jobs=[]
    last=0
    with open('orbits.csv') as file:rows=list(csv.DictReader(file))
    assert len(rows)==4
    for i,row in enumerate(rows,1):
        exact_brackets(row)
        p,e,x=[m.mpf(row[j]) for j in 'pex']
        c=solve(a,p,e,x)
        E,L,Q,A,B,C,D=c
        assert 0<e<1 and 0<x<1 and last<E<1 and Q>0 and L>0
        last=E
        assert A>B>C>1+m.sqrt(1-a*a)>1>D>0
        assert E*(B**2+a*a)>a*L and 2*E*B>a*L
        assert max(abs(R(a,E,L,Q,v)) for v in c[3:])<m.mpf('1e-175')
        res=carlson(a,c)
        o,u,g,pol,drag=res
        assert g>0 and err(o,target)<m.mpf('1e-120')
        assert err([*c,*u,g],map(m.mpf,[row[j] for j in 'E L Q ra rp r3 r4 Ur Ut Up Gamma'.split()]))<m.mpf('1e-120')
        log('Orbit',i,'E L Q A B C D',*c)
        log('gap',B-C,'Rprime(B)',m.diff(lambda r:R(a,E,L,Q,r),B),'2EB-aL',2*E*B-a*L)
        log('Ur Ut Up Gamma',*u,g,'polar,drag',pol,drag)
        print('Carlson Omega',*(m.nstr(v,86,strip_zeros=False) for v in o))
        log('target max relative error',err(o,target))
        jobs.extend([(i,a,c,res,h) for h in ('.023','.019')])
    benchmark()
    # No mpmath context changes inside worker threads
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        with open('opposite.csv','w') as out:
            writer=csv.writer(out)
            writer.writerow(['orbit','step','error','target_error','drift'])
            for run in pool.map(integrate,jobs):
                writer.writerow(check_ode(run))
