if not __debug__: raise SystemExit("Disable optimized Python before verification")
# (a) offsets measured by the splitting method alone -> even quartic -> s=2;  (b) spin differences with alternate's own estimate values
from math import hypot
ref={0:(-5.643e-4,1e-6),.5:(-2.034e-3,5e-6),1:(-1.415e-2,5e-5)}; spl={0:(-5.7e-4,2e-5),.5:(-4.68e-3,6e-5),1:(-3.49e-2,2e-4)}; T={0:(-5.0e-4,4e-5),.5:(-4.83e-3,5e-5),1:(-2.62e-2,2e-4)}
sg=lambda s:-1 if s==.5 else 1
off={s:(sg(s)*(spl[s][0]-ref[s][0]),hypot(spl[s][1],ref[s][1])) for s in ref}
for s in off: print('offset s=%g: %.3e +- %.1e  law %.3e'%(s,*off[s],-s*s*(2*s*s-1)/48))
x,ex=off[1]; h,eh=off[.5]; y,ey=16*h,16*eh
print('s^4 coeff %.4e +- %.1e (-1/24=%.4e)  s^2 coeff %.4e +- %.1e (1/48=%.4e)'%((4*x-y)/3,hypot(4*ex,ey)/3,-1/24,(y-x)/3,hypot(ex,ey)/3,1/48))
print('offset(2) = 20x-4y = %.4f +- %.4f   (-7/12 = %.4f)'%(20*x-4*y,hypot(20*ex,4*ey),-7/12))
K0=-0.0006425526; KT=lambda s:0.0346469055544*s*s-s**4/96; mis=lambda s:(12*s**4-7*s*s)/384
S=lambda D,s,on=0:(2*(D[0][0]-K0) if s==0 else sg(s)*D[s][0]-2*K0-KT(s)-on*mis(s))
for s in (.5,1):
    d=S(T,0)-S(T,s); a=S(ref,0)-S(ref,s,1); b=S(ref,0)-S(ref,s,0); e=hypot(2*T[0][1],T[s][1])
    print('alternate estimate, S(0)-S(%g) = %.4e ; fraction of mismatch %.3f +- %.3f'%(s,d,(d-b)/(a-b),abs(e/(a-b))))
for nm,D,c in (('splitting',spl,lambda s:s*s*(2*s*s-1)/48),('T estimate',T,mis)):
    for s in ref: v=D[s][0]+sg(s)*c(s); print(nm,s,'corrected %.3e  ref %.3e  residual %.1e +- %.1e'%(v,ref[s][0],v-ref[s][0],hypot(D[s][1],ref[s][1])))
g1,g2=-1.0075+7/12,-0.864+41/96; m=-1.415e-2-3*2.034e-3; print('graviton',g1,g2,' matter',m,' total',g1+m,g2+m,' raw covariant -> T reading',-1.0075+4*15/384)
