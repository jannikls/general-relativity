"""Fixed release choices versus numerical variants and independent unit checks."""
from products import members,assignments,distribution,check,multiply
import math,io,json
import numpy as np
from scipy.integrate import quad
from scipy.constants import h,e,hbar,c
from scipy.optimize import minimize_scalar
# Compare energy, angular frequency and cyclic frequency, for a test wave, not a strain refit.
z=.7; f=100.; H0=2.2e-18
T=math.log(2.5)
A=.019392;K=5.
def bump(x): return A*x*(1-x/T)*math.exp(-K*x)
def slope(x):return A*(1-2*x/T-K*x*(1-x/T))*math.exp(-K*x)
peak=minimize_scalar(lambda x:-bump(x),bounds=(0,T),method='bounded',options={'xatol':1e-14})
print('cancellation',slope(0),slope(T),quad(slope,0,T)[0],math.expm1(bump(T)/2),'largest shift',math.expm1(-peak.fun/2),'at z',math.expm1(peak.x))
check(slope(0)>.0192 and bump(T)==0 and -peak.fun<=A/K)
for b in [.435,.99,1.,1.005,10]:
    for t in [.1,1.91,10]:
        def alpha(x):return 2*t*(b-1)/(1+b*math.expm1(t*x))
        for end in (T,3.0):
            check(abs(alpha(0))>=abs(alpha(end)))
            check(abs(math.exp(quad(alpha,0,end)[0]/2)-(b+(1-b)*math.exp(-end*t)))<1e-12)
print('friction integral and endpoint checks OK')
for a in [0,1.5,2.5,3,4]:
    # Pick a tiny positive fractional dispersion at 100 Hz.
    E=h*f/e; coeff=1e-19/E**(a-2)
    expansion=lambda s:H0*math.sqrt(.3065*(1+s)**3+.6935)
    integral=quad(lambda u:(1+u)**(a-2)/expansion(u),0,z)[0]
    D=c*(1+z)**(1-a)*integral
    phase=lambda nu:-math.pi*(D/c)*(1+z)**(a-1)*coeff*(h/e)**(a-2)*nu**(a-1)
    w=2*math.pi*f
    direct=-w/2*quad(lambda u:coeff*(hbar*w*(1+u)/e)**(a-2)/expansion(u),0,z)[0]
    delay=-(a-1)*integral*coeff*E**(a-2)/2
    observed=(phase(f+.0001)-phase(f-.0001))/(.0002*2*math.pi)
    check(math.isclose(phase(f),direct,rel_tol=1e-12) and math.isclose(delay,observed,rel_tol=1e-8))
    print('power',a,'phase ratio',phase(f)/direct,'delay ratio',delay/observed)
# Resolve sensitivity to low-end support in m and trimming one change at a time.
grids={}
for path,t,m in members('MDR'):
    if path.endswith('mdr_plots.py'):ids=assignments(t.extractfile(m).read())['o3_events']
    if '/pdfs/' in path and path.endswith('_alpha_0p0_pdf.dat'):
        grids[path.split('/')[-1][4:-len('_alpha_0p0_pdf.dat')]]=np.loadtxt(io.BytesIO(t.extractfile(m).read()))
del grids['GW231123_135430']
check(len(grids)==83)
for n in (10000,40001):
    axis=np.linspace(max(g[0,0] for g in grids.values()),min(g[0,-1] for g in grids.values()),n)
    y3=multiply([grids[k] for k in ids],axis)
    y4=multiply(grids.values(),axis)
    start,stop=np.flatnonzero((y3>.001)|(y4>.001))[[0,-1]]
    for size,y in [(43,y3),(83,y4)]:
        for trim,zero in [(True,False),(True,True),(False,True)]:
            use=(axis>0)
            if trim:use[stop:]=False
            m=np.sqrt(axis[use])*1e11; p=y[use]
            if zero:
                p=np.r_[np.interp(0,axis,np.array(y,float)),p]
                m=np.r_[0,m]
            F=distribution(m,p)
            print('n',n,'events',size,'trim',trim,'zero',zero,'min m',m[0],'upper node',m[F>=.9][0],'interpolated',np.interp(.9,F,m))
