if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from math import pi,sqrt
import subprocess,os
def run(d,a,L,M,n,X,p):
    row=subprocess.check_output(['./qr',str(d),str(a),str(L),str(M),str(n),str(X),str(p),'2'],text=True)
    print(row.strip(),flush=True)
    return list(map(float,row.split()[11:]))
os.environ.pop("DETAIL",None)
for q in [.99,.992,.995,.998,.999]:
    d=sqrt(1-q*q)
    for L,n,X in [(4,9,6.5),(5,11,7.5)]:
        avg,P,Q,_=run(d,0,L,L,n,X,.65)
        print('axis',q,L,avg*d**8*(1-d)**4/pi**2,'anisotropy',P-Q,flush=True)
a=.051;q=.998;d=sqrt(1-q*q-a*a)
avg,P,Q,_=run(d,a/d,5,4,10,7,.65)
print('legacy',d,avg,avg*d**8*((1-d)**2+a*a)**2/pi**2,flush=True)
for d,a in [(.002,'L.69'),(.01,'L.73'),(.005,1.07)]:
    for X in [5,6,7,8]:
        run(d,a,4,3,10,X,.63)
