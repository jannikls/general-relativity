"""Independent currencies, thermal wing, and Page ODE check."""
import math as m
from collections import defaultdict
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_laguerre
from scatter import weights,mid
# Thermal wing bound: integrate the degree-five polynomial with a 4-point
# Laguerre rule. Exact for these degrees in exact arithmetic.
nodes,wts=roots_laguerre(4)
for i,(job,name) in enumerate(zip('ADEFGH',['pg','grav','photon','light','full','scalar'])):
    row,=[r for r in open('evidence/darwin.band.512') if r.startswith(job+' ') and r.split()[2]==name]
    a=float(row.split()[1]);s=m.sqrt(1-a*a);q=s-s*s*(1-s)/(4*(1+s))
    T=s/(4*m.pi*(1+s));om=a/(2*(1+s))
    x=34+nodes
    wing=0
    for mult,h in zip(weights[name],[0,.5,1,2]):
        for l in np.arange(h,5.51):
            c=a*(l*om+T*x)
            density=(8+(l*(l+1)+4*h*c+2*c*c)/8)**2
            wing+=mult*(1 if not h else 2)*(2*l+1)*wts.dot(density*(1+x))
    wing*=T/(2*m.pi*m.expm1(34))
    ref=list(open('evidence/darwin.transfer.512'))[i]
    assert abs(float(ref.split('[')[1].split()[0])/wing-1)<1e-8
    margin=min(abs(mid(t))-float(t.split()[-1][:-1]) for t in row.split('\t')[2:4])*m.pi*q/2
    assert margin>float(ref.split('[')[2].split()[0])>wing
    print(name,'thermal bound',wing,'endpoint-based margin',margin)
# Separate spin down in log mass u=-ln(M/M0); variables s^2, Srad/M0^2, t/M0^3.
rates=defaultdict(list)
for row in open('evidence/rates.txt'):
    f,*p=row.split()
    rates[f].append(list(map(float,p)))
for row in list(open('evidence/darwin.transfer.512'))[-9:]:
    f,x,v,*_=row.split()
    a0=float(x); lo,hi=np.fromstring(v.split(']')[0][1:],sep=',')*1e-12
    data=np.array(rates[f])
    assert np.all(data[:-1,1]==data[1:,0])
    def ode(u,y):
        s=m.sqrt(max(0,y[0]));j=np.searchsorted(data[:,1],s)
        l,_,*r=data[j]
        F,G,H=np.array(r).reshape(3,4)@((s-l)**np.arange(3,-1,-1))
        assert F>0 and G>2*F and H>0
        return [2*(1-y[0])*(G/F-2),m.exp(-2*u)*H/F,m.exp(-3*u)/F]
    def cross(u,y):return y[1]-2*m.pi*m.exp(-2*u)*(1+m.sqrt(y[0]))
    cross.terminal=True
    v=solve_ivp(ode,[0,1],[1-a0*a0,0,0],atol=2e-14,rtol=3e-13,method='DOP853',events=cross,max_step=.0008)
    z,rad,t=v.y_events[0][0];res=m.sqrt(1-z)
    print(f,x,'Page spin',res,'time',t,'inside Arb',lo<res<hi)
    assert lo<res<hi
for row in open('evidence/darwin.point.512'):
    k,_,g,A,G,*_=row.split('\t')
    a,h,l,mz,w=map(float,k.split())
    s=m.sqrt(1-a*a);X=(w*2*(1+s)-a*mz)*2*m.pi/s
    eta=-1 if h==.5 else 1
    n=1/(m.exp(abs(X))-eta)
    em=mid(g)/(m.exp(X)-eta)
    b=n-m.copysign(em,X)
    rel=b*m.log(b/n)-eta*(1+eta*b)*m.log((1+eta*b)/(1+eta*n))
    assert mid(G)>0 and abs(mid(G)-rel)<2e-13 and abs(mid(A)-X*em-rel)<2e-13
print('24 entropy gaps and first laws OK')
for h,r in [(2,'0.8727 2 2 2 0.52'),(.5,'0.897 0.5 0.5 0.5 0.12')]:
    a,_,l,mz,w=map(float,r.split());s=m.sqrt(1-a*a);T=s/(4*m.pi*(1+s))
    X=(a*mz/(2*(1+s))-w)/T
    g=mid(next(v.split('\t')[2] for v in open('evidence/darwin.point.512') if v.startswith(r+'\t')))
    eta=-1 if h==.5 else 1
    n=1/(m.exp(X)-eta)
    em=g/(m.exp(-X)-eta)
    for case,z,b in [('control',X,n+em),('attenuation' if h==2 else 'drop Pauli',X,n*(1+g) if h==2 else n+g),
                     ('lab',w/T,n+g/(m.exp(-w/T)-eta))]:
        residual=z*(b-n)-X*em
        print(h,case,'first-law residual',residual)
        assert (abs(residual)<1e-12)==(case=='control')
