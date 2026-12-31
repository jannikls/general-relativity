# A supplementary decimal model, using the independent solver only.
from scatter import summation,response
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
for cut,n in [(7,10),(11,14)]:
    xx=[];yy=[]
    with open('weyl.txt','w') as stream:
        for i in range(-4,5):
            a=round(.9448+.0006*i,6)
            m,count=summation(a,.5,cut,n)
            xx.append(a);yy.append(response(a,m))
            print('Weyl',cut,n,a,count,yy[-1])
            print('%.6f'%a,*['%.17g'%v for v in m],file=stream)
    for k in range(3):
        F=CubicSpline(xx,np.asarray(yy)[:,k])
        print('diagnostic Weyl',cut,n,['area','pole','equator'][k],brentq(F,xx[0],xx[-1]))
print('exact decimal inputs for last Weyl run')
print(open('weyl.txt').read())
