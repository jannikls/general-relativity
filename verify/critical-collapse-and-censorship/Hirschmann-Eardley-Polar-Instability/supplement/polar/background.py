"""Re-use only the spherical HE interval initial data and spherical Taylor engine."""
import sys
sys.dont_write_bytecode=True
sys.path.insert(0,'../axial/he')
from certify_css import arb,acb,ctx,read,box,endpoints,coeffs,validate
__author__='Jannik Schilling'
def run():
    ctx.dps=145
    p=[v+box(arb('1.01e-93')) for v in read('background_root')]
    grids=[[0,64,80,100,125,156,195,244,305,381,476,595,744,930,1024],
           [4096,3840,3776,3696,3596,3471,3360,3190,2980,2720,2400,2000,1600,1280,1024],
           [4096,4352,4416,4496,4596,4721,4832,5010,5230,5510,5850,6144,6300]]
    n=175
    left,right=endpoints(p)
    for idx,knots in enumerate(grids):
        y=right if idx else left
        with open('.build/bg'+str(idx),'w') as stream:
            for j,k in zip(knots,knots[1:]):
                x=acb(j)/4096; h=acb(k-j)/4096
                P=coeffs(y,x,h,p,n)
                y=[q(1) for q in P]
                rec=[]
                validate(P,x,h,p,y,n,rec)
                e=rec[0][-1][0]
                print(j,k,e.str(6),max(t.real.rad() for t in y).str(5),flush=True)
                if j==4096:
                    y[1]=1+h*y[1]
                print(j,k,n,e.str(12).replace(' ','_'),file=stream)
                for q in P:
                    print(' '.join(q[i].real.str(110).replace(' ','_') for i in range(n+1)),file=stream)
if __name__=='__main__':run()
