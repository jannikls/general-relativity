"""Hamiltonian-constrained diagonal IX tests on the reduced and fourth-order systems."""
from guard import archive, files
files('ix.so')
import ctypes as C, platform, sys
import scipy, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from frame import curvature
print('linux-a',platform.machine(),sys.version.split()[0],np.__version__,scipy.__version__)
fun=C.CDLL('./ix.so').evaluate
vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
fun.argtypes=[C.c_int,vec,vec,vec,vec]
fun.restype=None
zero=np.zeros(3)
def calc(y,n,c,mode=0):
    out=np.empty(19)
    fun(mode,np.ascontiguousarray(y),n,c,out)
    if not np.all(np.isfinite(out)): raise ArithmeticError(out)
    if mode and not out[15]: raise ArithmeticError('singular acceleration matrix')
    return out
def ic(n,c,beta,z,mode):
    y=np.zeros(14)
    y[1:4]=beta
    y[5:8]=z
    def fill(a):
        y[4]=a
        if mode:
            # match the order-reduced initial acceleration and its time derivative
            f=calc(y,n,c)
            y[8:11]=f[5:8]
            def accel(h):
                t=y.copy()
                t[:8]+=h*f[:8]
                return calc(t,n,c)[5:8]*np.exp(-2*t[0])
            eps=2.e-5
            y[11:14]=(accel(eps)-accel(-eps))/(2*eps)
        return calc(y,n,c,mode)[14]
    a=brentq(fill,.02,.56,xtol=1.e-15)
    if not (abs(fill(a))<2.e-13): raise AssertionError('integrate.py check 36')
    return y
def kas(u):
    return np.array([-u,1+u,u*(u+1)])/(1+u+u*u)
def test_kasner():
    mx=0.
    for u in (1,1.51,2,7,30):
        p=kas(u)
        y=np.zeros(14); y[4]=1/3; y[5:8]=p-1/3
        z=-np.prod(p)
        ref=calc(y,zero,zero)
        for i,c in enumerate(np.eye(3)):
            f=calc(y,zero,c)
            rho=[-8*z*(4-15*z),-1408*z*z,0][i]
            src=[-16*z*(p+1)*(3*p**2+6*p-4),384*z*p*(p-1)*(p+8),zero][i]
            num=f[4]-ref[4]+f[5:8]-ref[5:8]+f[14]/6
            mx=max(mx,abs(f[14]/2-rho),np.max(abs(num-src)))
    if not (mx<2e-12): raise AssertionError(mx)
    print('Kasner limit max abs source/constraint error',mx)
def solve(n,c,bet,z,mode,span,step,record=None):
    y=ic(n,c,bet,z,mode)
    t=np.linspace(0,span,201)
    length=14 if mode else 8
    sol=solve_ivp(lambda s,b:calc(b,n,c,mode)[:length],(0,span),y[:length],method='DOP853',
                  t_eval=t,rtol=2e-12,atol=2e-14,max_step=step)
    if not sol.success: raise RuntimeError(sol.message)
    Y=sol.y.T
    f=np.array([calc(i,n,c,mode) for i in Y])
    a=np.exp(Y[:,0])
    A=Y[:,4]
    P=Y[:,5:8]/(3*A[:,None])+1/3
    res=abs(f[:,14])/(6*A*A+(Y[:,5:8]**2).sum(axis=1))
    # check contractions by constructing the 4D connection from actual solved jets
    err=0.
    for i in range(0,len(t),20):
        v=a[i]**2*(A[i]+Y[i,5:8])
        # OR uses GR w inside action coefficients. Trace drops out.
        w=(f[i,5:8] if mode else calc(Y[i],n,zero)[5:8])*a[i]**2+2*a[i]**2*A[i]*v
        x=n*np.exp(2*(Y[i,0]+Y[i,1:4]))
        _,X,D,J,_=curvature(v,w,x)
        target=f[i,16:]*a[i]**np.array([12,16,16])
        val=np.array([J,X**2,D**2])
        err=max(err,np.max(abs(val-target)/(1+abs(target))))
    if not (err<1.e-10): raise AssertionError(err)
    if mode:
        if not (np.all(f[:,15]*f[0,15]>0)): raise AssertionError('integrate.py check 81')
        if not (np.max(res)<1e-9): raise AssertionError(np.max(res))
    if record:
        np.savetxt(record+'.csv',np.column_stack((t,Y,P,res,f[:,15:])),delimiter=',',fmt='%.16g',
          header='s,alpha,b1,b2,b3,A,z1,z2,z3,'+('w1,w2,w3,j1,j2,j3,' if mode else '')+'P1,P2,P3,scaled_constraint,det_or_placeholder,Jhat,X2hat,Y2hat')
    return Y,P,np.max(res),np.min(abs(f[:,15])),err
def exponent_check(y,n):
    # Recover the top single-axis coefficients from the full frame polynomial,
    # evaluating on nine roots of unity with measured v,w held fixed.
    a=np.exp(y[0])
    v=a*a*(y[4]+y[5:8])
    w=a**4*y[8:11]+2*a*a*y[4]*v
    x=n*np.exp(2*(y[0]+y[1:4]))
    fs=[]
    for root in np.exp(2j*np.pi*np.arange(9)/9):
        _,X,D,J,_=curvature(v,w,[root,0,0])
        fs.append([J,X*X,D*D])
    coeff=np.fft.fft(np.array(fs),axis=0)/9
    top=coeff[[6,8,6],[0,1,2]]
    shear=(v[0]-np.mean(v))**2
    expected=np.array([-4/9,16/9,144*shear])
    if not (np.max(np.abs(top-expected))<1e-10): raise AssertionError('integrate.py check 102')
    return np.abs(top)*x[0]**np.array([6,8,6])/a**np.array([12,18,18])/[1,1,shear]
def main():
    test_kasner()
    z=kas(2)-1/3
    print('RAW mode: n, operator, max_scaled_constraint, min_abs_det, max_frame_err, step_halving_max, log_slopes, frozen_gap')
    for nn in (.005,.35):
        n=np.full(3,nn)
        b=np.array([.18,-.07,-.11])
        for name,c in [('J',np.array([.00035,0.,0.])),('Q',np.array([0.,.00005,.000035])),('M',np.array([.0002,.00004,.00003]))]:
            span=-.055
            label='raw'+name+str(nn)
            Y,P,res,det,err=solve(n,c,b,z,1,span,.001,record=label)
            YY=solve(n,c,b,z,1,span,.0005)[0]
            conv=np.max(abs(Y-YY))
            if not (conv<1e-8): raise AssertionError('integrate.py check 117')
            deltaQ=3*(Y[-1,0]-Y[0,0])
            slopes=np.log(exponent_check(Y[-1],n)/exponent_check(Y[0],n))/deltaQ
            pbar=1/3+(Y[-1,1]-Y[0,1])/deltaQ
            target=np.array([12*pbar-4,16*pbar-6,12*pbar-6])
            if not (max(abs(slopes-target))<2.e-9): raise AssertionError('integrate.py check 122')
            frozen=np.array([12*P[0,0]-4,16*P[0,0]-6,12*P[0,0]-6])
            print(nn,name,res,det,err,conv,slopes,'integrated_err',max(abs(slopes-target)),'frozen_gap',max(abs(slopes-frozen)))
    print('ORDER REDUCED: all three structure constants positive, towards decreasing volume')
    n=np.full(3,.06)
    span=-7.8
    ref,P0,res,_,err=solve(n,zero,zero,z,0,span,.025,record='gr')
    print('GR','alpha_end',ref[-1,0],'P_in',P0[0],'P_out',P0[-1],'res',res,'frame',err)
    if not (P0[0,0]<0 and P0[-1,0]>0): raise AssertionError('integrate.py check 130')
    for name,c in [('J',np.array([1.e-14,0.,0.])),('X2',np.array([0.,1.e-21,0.])),
            ('Y2',np.array([0.,0.,1.e-21])),('Q',np.array([0.,1.e-21,1.e-21]))]:
        Y,P,res,_,err=solve(n,c,zero,z,0,span,.025,record='or'+name)
        YY,PP,rr,_,_=solve(n,c,zero,z,0,span,.0125)
        half,Ph,rh,_,_=solve(n,c/2,zero,z,0,span,.025)
        d=P-P0
        print(name,c,'P_shift_end',d[-1],'peak_shift',np.max(abs(d)),'res',res,'half_res',rh,
              'step_halving_P',np.max(abs(P-PP)),'linearity',np.max(abs(2*(Ph-P0)-d)),'frame',err)
        if not (res<1.e-5 and np.max(abs(P-PP))<1e-8): raise AssertionError('integrate.py check 139')
    files('rawJ0.005.csv', 'rawJ0.35.csv', 'rawQ0.005.csv', 'rawQ0.35.csv', 'rawM0.005.csv', 'rawM0.35.csv', 'gr.csv', 'orJ.csv', 'orQ.csv', 'orX2.csv', 'orY2.csv')
    print('PASS')
if __name__=='__main__': main()
