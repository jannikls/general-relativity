"""Non-rigorous unfurled integral test. Direct evaluation of occupation numbers."""
import mpmath as mp
mp.mp.dps=88
def flux(alpha,t):
    fermion=t is None
    vals=[]
    for m in ([-mp.mpf('.5'),mp.mpf('.5')] if fermion else range(-2,3)):
        def f(w):
            x=w-m*alpha
            if x==0:return mp.mpf(0)
            if fermion:return -w*w*x*(x*x+mp.mpf('.25'))/(mp.exp(2*mp.pi*x)+1)
            g=w*w*(1+t)
            if m==0:g=(4+x*x+4*alpha**2+w*w)*(1-t)
            if abs(m)==1:
                g=(4+x*x)*(1+t/2)+(3*alpha**2+w*w)*(1-t/2)-3*m*alpha*x*t
            return -w**3*x*x*(1+x*x)*g/(9*mp.expm1(2*mp.pi*x))
        sides=[0]+([m*alpha] if m>0 else [])+[max(m*alpha,0)+1,mp.inf]
        vals.append(mp.quad(f,sides))
    return sum(vals)
for t,label in zip([mp.mpf(1),mp.mpf(0),mp.mpf('-.5'),None],['pole','avg','equator','neutrino']):
    line=next(v for v in open('data/arb.txt') if v.startswith('512 '+label+' 66 '))
    for endpoint,sgn in zip(line.split()[3:5],[-1,1]):
        p=mp.mpf(endpoint)
        val=flux(p/mp.sqrt(1-p*p),t)
        print(label,endpoint,mp.nstr(val,11),flush=True)
        if mp.sign(val)!=sgn:raise ArithmeticError(label)
v=flux(mp.mpf(1),mp.mpf('-.5'))
print('equator at unity error',mp.nstr(v+mp.mpf(23)/62370,10))
if abs(v+mp.mpf(23)/62370)>mp.mpf('1e-80'):raise ArithmeticError(v)
