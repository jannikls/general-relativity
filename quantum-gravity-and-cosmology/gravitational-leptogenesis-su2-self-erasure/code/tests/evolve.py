"""Diagnostic at double precision, without upstream RHS, integrator or parsers."""
import re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from math import sin,cos,sinh,cosh,exp,sqrt,pi,log10
def load(task,k):
    src=Path('results/x86b/'+task+'-512.txt').read_text().split('PASS')[k]
    def nums(line):
        return [float(a or '0') for a in re.findall(r'(?:^| )\[?([0-9eE+.\-]*)(?= \+/-|$| \[| [0-9])',line.replace('[+/-','[0 +/-'))]
    rows=np.array([nums(l) for l in src.splitlines() if l.startswith(('[','0','1'))])
    props={key:float(v) for key,v in re.findall(r'(\w+) \[([^ ]+) \+/-',src)}
    return rows,props
def solve(lhs,start,end,v):
    result=solve_ivp(lhs,(start,end),v,method='DOP853',dense_output=True,
        atol=2e-17,rtol=3e-13,max_step=.002)
    assert result.success
    return result.sol
def yield_factor(rho):
    th=(30*rho*1e10/(pi**2*106.75))**.25
    a=th*2.435323e13/131.7
    return a,7/(2528*pi**2)/(a*a*(4*rho*1e10/(3*th)))
g=60
h0=sqrt(16*(1-cos(1.05))/3)
q=h0/30
def nonlinear(w,kind):
    rows,d=load(kind,int(w>0))
    assert rows.shape==(22 if kind=='decay' else 16,11),rows.shape
    seed=1e-3 if kind=='large' else 1e-6
    v=np.array([1.,0,0,0,0,4.2,-5*h0/9,q+seed,q-seed,q,q*h0,q*h0,q*h0,0])
    def state(t,v,output=False):
        a,u,b,x,y,ax,z,X,Y,Z,E,F,R,D=v
        nu=w*exp(2*u)
        gap=2*nu*sinh(2*b)
        L=3*x*x+y*y+gap*gap/4
        G=16*nu*cosh(2*b)*(y*y-gap*gap/4)+24*gap*x*y
        if not fluid:
            p,m,l=exp(2*(u+b)),exp(2*(u-b)),exp(-4*u)
            i,j,k=-g*Y*Z-w*(X-Y),-g*X*Z+w*(X-Y),-g*X*Y
            S,T,U=E**2/p+p*i**2,F**2/m+m*j**2,R**2/l+l*k**2
            D+=(S+T+U+z*z*a*a)/2+32*a**4*sin(ax/8)**2
        H=sqrt((D/a**2+L)/3)
        if output:return a,G,D,L*a*a,16/H,v[-1]/D
        out=np.zeros(14)
        out[:5]=a*H,x,y,-2*H*x-gap**2/6,-2*H*y-nu**2*sinh(4*b)
        if not fluid:
            out[3]+=(2*U-S-T)/(6*a*a)
            out[4]+=(T-S)/(2*a*a)
            out[5:10]=z,-(2*H+gam*a)*z-4*a*a*sin(ax/4)-9*(i*E+j*F+k*R)/(a*a),E,F,R
            out[10]=(2*(x+y)-3*a*gam)*E+p*(w*(p*i-m*j)+g*(Z*m*j+Y*l*k)+9*z*i)
            out[11]=(2*(x-y)-3*a*gam)*F+m*(w*(m*j-p*i)+g*(Z*p*i+X*l*k)+9*z*j)
            out[12]=(-4*x-3*a*gam)*R+l*(g*(Y*p*i+X*m*j)+9*z*k)
            out[13]=a*gam*((a*z)**2+3*(E**2/p+F**2/m+R**2/l))
        return out
    before=[(.677,0),(.700,1)] if kind=='decay' else [(.679,0)]
    lo=0
    data=[]
    for end,gam in before+[(1.5,0)]:
        fluid=end==1.5
        s=solve(state,lo,end,v)
        for t in rows[:,0]:
            if lo<=t<=end and (t!=lo or t==0):
                data.append(state(t,s(t),True))
        v=s(end)
        lo=end
        if end==before[-1][0]:
            v[-1]=state(end,v,True)[2]
    a,G,rho,J,ratio,frac=np.array(data).T
    assert min(a)>0 and a[-1]>10000
    ay,f=yield_factor(rho[-1])
    Y=544*J[-1]*f
    errors=[max(abs(a/rows[:,1]-1)),max(abs(G-rows[:,5]))/max(abs(rows[:,5])),
        max(abs(ratio/rows[:,3]-1)),abs(J[-1]/d['J']-1),abs(Y/d['Y_bound']-1)]
    print(kind,w,'Y',Y,'errors a G ratio J Y',*errors)
    assert max(errors)<2e-5 and errors[0]<2e-9
    for t,col,sg in [(.6,3,1),(.64,3,-1),(.675,2,-1),(.677,2,1)]:
        assert sg*(rows[rows[:,0]==t,col][0]-1)>0
    if kind=='decay':
        heat=rows[rows[:,0]==.70,-1][0]
        print('heat',heat,'calculated',min(frac[rows[:,0]==.70]))
        assert heat>.99923 and abs(heat-min(frac[rows[:,0]==.7]))<1e-9
        assert rows[rows[:,0]==.73,3][0]<1<rows[rows[:,0]==.75,3][0]
        if w>0:
            for t in [0,.6,.64,.675,.677,.685,.70,.73,.8]:
                print('rounded row check',*rows[rows[:,0]==t][0,[0,1,3,5,10]])
def modes(k):
    # Background H by constraint. Canonical momenta for b,t proportional to a^2 b',t'-2 phi' b.
    rows,d=load('modes',int(k==32))
    assert rows.shape==(13,8)
    K=np.array([k,k,-k,-k])
    v=np.zeros(21,dtype=complex)
    v[:5]=1,4.2,-5*h0/9,q,h0*q
    def bg(y):
        a,X,z,p,e=y[:5].real
        H=sqrt((z*z/2+32*a*a*sin(X/8)**2+1.5*(e*e+g*g*p**4)/(a*a))/3)
        return a,X,z,p,e,H
    b,B,t,D=v[5:].reshape(4,4)
    b[::2]=t[1::2]=1/(2*sqrt(k))
    B[:]=(-bg(v)[-1]-1j*k)*b
    D[:]=-1j*k*t-2*h0*q*b
    def rhs(eta,y):
        a,X,z,p,e,H=bg(y)
        b,B,t,D=y[5:].reshape(4,4)
        o=np.empty_like(y)
        o[:5]=a*H,z,-2*H*z-4*a*a*sin(X/4)+27*g*p*p*e/(a*a),e,-g*p*p*(2*g*p+9*z)
        mass=k*k+2*g*K*p-9*z*(K+g*p)
        mix=2*g*p*p*(K+g*p)
        tp=D+2*e*b
        o[5:].reshape(4,4)[:]=B/a**2,(-a*a*k*k+2*(e*e-g*g*p**4))*b+mix*t-2*e*tp,tp,-mass*t+mix*b
        return o
    end=.679
    s=solve(rhs,0,end,v)
    r=s(end)
    ar,*_,hr=bg(r)
    bb,BB=r[5:].reshape(4,4)[:2]
    u,du=ar*bb,BB/ar+hr*ar*bb
    spec=sum(abs(u)**2+abs(du/k)**2)
    norm=4e-10*k**3/pi**2
    pred=[]
    for time in rows[:,0]:
        if time<=end:
            a=bg(s(time))[0]
            b,B=s(time)[5:].reshape(4,4)[:2]
            bp=B/a**2
        else:
            phase=k*(time-end)
            a=ar*(1+hr*(time-end))
            b=(u*cos(phase)+du/k*sin(phase))/a
            bp=(du*cos(phase)-k*u*sin(phase)-ar*hr*b)/a
        pred.append([a,norm*sum(abs(b[:2])**2),norm*sum(abs(b[2:])**2),sum(K*(abs(bp)**2-k*k*abs(b)**2))])
    ay,f=yield_factor(3*(ar*hr)**2)
    Y=f*norm*k**3*spec*(1+(ar*hr/(ay*k))**2)
    errs=np.max(abs(np.array(pred)-rows[:,[1,3,4,5]]),axis=0)/np.max(abs(rows[:,[1,3,4,5]]),axis=0)
    print('linear',k,'spec',spec,'Y',Y,'eta',7.04*Y,'errors a P+ P- G',*errs)
    assert max(errs)<1e-7 and abs(spec/d['sum_amplitude_sq']-1)<1e-7 and abs(Y/d['Y_per_dlnk_bound']-1)<1e-7
for kind in ['helical','decay','large']:
    for w in [-8,8]:nonlinear(w,kind)
for k in [16,32]:modes(k)
print('independent evolution PASS')
