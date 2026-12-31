"""Convert spectra to Volkov-Wipf appendix conventions, using balls.py as the engine."""
import sys,contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    from balls import Q,row,zeta,log,emit,check,bits
print('bits',bits)
a=row(Q(7,2),Q(3,2),2,Q(-25,2),1)
b=row(Q(7,2),Q(5,2),2,Q(-9,2),1)
y=(zeta['N.g'][1]-17*log(2))/2-Q(581,45)*log(4)
check(zeta['S.g'][1],Q(5,6)*a[1]-b[1]/2+Q(509,45)*log(3))
emit('A36.first',a[1])
emit('A36.second',b[1])
emit('A51',y)
