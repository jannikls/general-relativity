from scipy.integrate import quad
from scipy.optimize import root
import csv,math
v={x['quantity']:float(x['lower'])/2+float(x['upper'])/2 for x in csv.DictReader(open('data/bounds.tsv'),delimiter='\t')}
u,h=v['twin/l'],v['twin/h']
def A(x):
 n=(x-u)**3*(x-h)
 return n/(n+2*x**3-u*x*x)
def F(b,s,k):
 return quad(lambda y:b/math.sqrt(1-b*b*y*y*A(1/y)),0,1/s,epsabs=1e-12,epsrel=2e-13)[0]-(2*k+1)*math.pi/2
def G(z):
 x,y,b,c=z
 return [F(b,x,1),F(c,x,2),F(b+v['finite/Kerr/0/W1'],y,1),F(c+v['finite/Kerr/0/W2'],y,2)]
z=root(G,[2.25,2.48,4.88,4.996],tol=1e-11)
print(z.x,z.fun)
