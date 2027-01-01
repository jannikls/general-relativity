"""Independent comparison of the two supplied scattering paths at zero spin."""
import os,sys
os.chdir('scratch');sys.path.insert(0,'.')
from fdr import run
from gamma import Gam
for w in (.3,.3736716844,.4,.45):
 z=run(w)(-60.)
 for ell,k in [(2,0),(4,2)]:
  F=1/abs(z[k])**2;T=Gam(0.,w*ell/2,ell,ell)[0]
  print(ell,w*ell/2,F,T,'absolute difference',abs(T-F),'relative',abs(T/F-1))
  assert abs(T-F)<2e-6
