if not __debug__: raise SystemExit("Disable optimized Python before verification")
# kq.py : fast quadrature of the 15 invariants and the curvature-log integrals on extremal Kerr, then heavy-copy constants K (pair, boson sign) for s=1/2
import numpy as np
g,w=np.polynomial.legendre.leggauss(160); v_=(g+1)/2; u=v_**4; R=1/u; WR=w/2*4*v_**3/u**2; r,c=np.meshgrid(R,g,indexing='ij'); W=np.outer(WR,w)
def I(f): return (W*(r*r+c*c)*f).sum()
z=r-1j*c; zb=r+1j*c; S=r*r+c*c; D=(r-1)**2; s2=1-c*c
def geo():
    ar,ac=-1/z,1j/z; br,bc=-1/zb,-1j/zb; arr,acc=1/z**2,-1/z**2; brr,bcc=1/zb**2,-1/zb**2
    return (D*arr+2*(r-1)*ar+s2*acc-2*c*ac)/S,(D*brr+2*(r-1)*br+s2*bcc-2*c*bc)/S,(D*ar*ar+s2*ac*ac)/S,(D*ar*br+s2*ac*bc)/S,(D*br*br+s2*bc*bc)/S
la,lb,aa,ab,bb=geo()
names='LaLa LaLb LbLb Laaa Laab Labb Lbaa Lbab Lbbb aaaa aaab abab aabb abbb bbbb'.split()
F=dict(zip(names,[I(x) for x in (la*la,la*lb,lb*lb,la*aa,la*ab,la*bb,lb*aa,lb*ab,lb*bb,aa*aa,aa*ab,ab*ab,aa*bb,ab*bb,bb*bb)]))
L=dict(P2=I(1/z**6),lzP=I(np.log(z)/z**6),lzbP=I(np.log(zb)/z**6))
if __name__=='__main__':
    for k,v in F.items(): print('  ',k,'%.15f %+.0ei'%(v.real,v.imag))
    for k,v in L.items(): print('  ',k,'%.15f %.15fi'%(v.real,v.imag))
