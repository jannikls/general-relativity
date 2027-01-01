import sys; sys.argv=['x','60','320']
exec(open('fd.py').read().split("if __name__")[0])
import numpy as np
w0=qnm(2,acb(0.373671684,-0.088962316)); g0,_=lin(2,w0)
from numpy.polynomial import chebyshev as C_
x=np.array([float(a.mid()) for a in xs]); v=np.array([complex(a) for a in g0]); c=C_.chebfit(x,v,45); print(abs(C_.chebval(x,c)-v).max(),abs(c[-3:]))
np.savez('qnm220.npz',c=c,w=complex(w0))
