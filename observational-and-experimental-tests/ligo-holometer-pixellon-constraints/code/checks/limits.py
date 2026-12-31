"""Small-angle Abel limit and input selection controls."""
from flint import arb as A,ctx
import numpy as np
ctx.prec=420
for L in map(A,['0.125','1','8','100']):
    target=(((1+L**2).sqrt()+1)/2).log()
    assert target>0
    for theta in map(A,['1e-8','1e-16','1e-24']):
        x=theta.cos(); q=(-theta/L).exp()
        ratio=(q-x+(1-2*q*x+q*q).sqrt())/(1-x)
        delta=(-(1-q).log()-ratio.log())/q
        assert abs(delta-target)<100*theta
    print('Lambda',L,'limit',target.str(15),'last difference', (delta-target).str(6))
s=np.loadtxt('data/s5.txt')
fig=np.loadtxt('data/s5_figure.txt')
print('additional S5 plot positions',np.setdiff1d(fig[:,0],s[:,0]),'unresolved',np.isnan(fig[:,1]).sum())
print('repeated plot positions',len(fig)-len(np.unique(fig[:,0])))
print('15 live pairs per key',15*814,'66 pairs per key',66*814)
