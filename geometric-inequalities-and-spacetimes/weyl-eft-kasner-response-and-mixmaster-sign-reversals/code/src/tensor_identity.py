from guard import archive, files
files('walls.json')
import sympy as s
import json
from frame import curvature
v,w,x=[s.symbols(t+'1:4') for t in 'vwx']
W,X,Y,J,scal=curvature(v,w,x,s.expand)
r=[(x[i]**2-(x[j]-x[k])**2)/2 for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]]
a=[r[i]/2-w[i]/2+sum(v)*v[i]-v[i]**2 for i in range(3)]
b=[(x[i]*(v[j]+v[k]-2*v[i])+(x[j]-x[k])*(v[j]-v[k]))/2 for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]]
e=[y-sum(a)/3 for y in a]
if not (s.expand(scal-sum(r)-2*sum(w)+sum(v)**2-sum(y*y for y in v))==0): raise AssertionError('tensor_identity.py check 10')
print('pair matrix W first rows',W[0],W[3])
for i in range(6):
    for j in range(6):
        expected=-e[i%3] if i==j else ((-1 if i<3 else 1)*b[i%3] if i%3==j%3 else 0)
        if not (s.expand(W[i][j]-expected)==0): raise AssertionError((i,j,s.expand(W[i][j]-expected)))
if not (s.expand(Y+16*sum(i*j for i,j in zip(e,b)))==0): raise AssertionError('tensor_identity.py check 16')
data=json.load(open('walls.json'))
for name,f in zip(('J','X2','Y2'),(J,X**2,Y**2)):
    coeff={tuple(map(int,key.split(',')))+tuple(row[:6]):s.Rational(row[-1]) for key,rows in data[name].items() for row in rows}
    if not (coeff==s.Poly(f,*x,*v,*w,domain=s.QQ).as_dict()): raise AssertionError('tensor_identity.py check 20')
    print(name,len(coeff),'coefficients from tensor matched')
print('PASS off-shell 4D identity')

