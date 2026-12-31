from analyze import *
# Manufacture a fixed rational input model from the independently integrated rates.
for name in ['pg','light','full']:
 A=sorted({a for r,a,h in data if r=='page'},reverse=True)
 W=np.array([totals('page',a,mix[name])[:3] for a in A],float)
 S=np.sqrt(1-np.array(A)**2)
 W[:-1,1]/=A[:-1];W[-1,1]=(4*W[-2,1]-W[-3,1])/3
 F=CubicSpline(S,W)
 for j in range(len(S)-1):
  print(name,*['%.17g'%v for v in [S[j],S[j+1],*F.c[:,j,:].T.ravel()]])
