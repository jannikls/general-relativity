"""Diagnostic quadrature only. The proof uses uniform C^1 bounds on the bump."""
import mpmath as mp
mp.mp.dps=45
def ratio(ell,Q,n):
    C=3/(2*Q)
    L=mp.sqrt(C*C+(ell-1)*(ell+2))
    t=2*Q*Q/(1-Q*Q)
    R=(3+mp.sqrt(9-8*Q*Q))/2
    U=lambda r:(r*r-2*r+Q*Q)/r**4
    speed=lambda r:U(r)*r*r
    diag=lambda r:3*(r-1)/(2*r*r)-1j*(1+t*speed(r))
    entry=lambda r,sgn:mp.sqrt(U(r))*(t*(r-Q*Q)/Q+1j*(C+sgn*L))
    bump=lambda r:mp.exp(4-1/((r-4)*(5-r)))
    z1=lambda r:(speed(r)*mp.diff(bump,r)+diag(r)*bump(r))/entry(r,1)
    left=right=mp.mpf(0)
    for k in range(n):
        r=4+(mp.mpf(k)+mp.mpf('0.5'))/n
        x2=1-U(r)/U(R)
        g1=speed(r)*mp.diff(z1,r)-diag(r)*z1(r)-entry(r,-1)*bump(r)
        left+=x2*(abs(z1(r))**2+bump(r)**2)/speed(r)
        right+=abs(g1)**2/(x2*speed(r))
    return mp.sqrt(left/right)
for fixed in (False,True):
    for k in (8,16,32,64,128):
        level=2 if fixed else k
        Q=mp.mpf(k)**(-4)
        vals=[ratio(level,Q,n) for n in (128,256)]
        print('ell',level,'Q',mp.nstr(Q,6),'norm ratio',mp.nstr(vals[1],11),'scaled',mp.nstr(vals[1]*(Q if fixed else 1/mp.mpf(k)**2),10),'relative drift',mp.nstr(abs(vals[1]/vals[0]-1),5))
        if abs(vals[1]/vals[0]-1)>mp.mpf('1e-8'): raise ArithmeticError('quadrature resolution')
print("PASS convergence check")
