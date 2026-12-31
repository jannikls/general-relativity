"""Exact rational sign and moment check on the counterexample's starting data."""
from fractions import Fraction as F
import math
data={row.split()[1]:[F(x) for x in row.split()[3:]] for row in open('evidence/sources.txt') if row.startswith('pg ') and row.split()[2]=='0.872700'}
def bernstein(mu):
 p=[F(0)]*17
 for j,w in enumerate(mu):
  n=2*j
  for k in range(j+1):p[j-k]+=w*F((2*n+1)*(-1)**k*math.comb(n,k)*math.comb(2*n-2*k,n),2**(n+1))
 assert sum(2*c/(2*j+1) for j,c in enumerate(p))==mu[0]
 return [sum(p[j]*F(math.comb(k,j),math.comb(16,j)) for j in range(k+1)) for k in range(17)]
G,A=data['Q'],data['D']
b=bernstein(G)
assert min(b)>F('0.0003199')
print('G positive. Smallest degree-16 Bernstein coefficient in t',min(b))
alt=[G[0]];r=1
for j in range(1,17):
 r*=F(14-2*j,13+2*j)
 alt.append(G[0]*F(99,100)*r)
assert min(bernstein(alt))==G[0]/200
print('Redistributed G positive. Minimum',G[0]/200)
changed=[a-g+y for a,g,y in zip(A,G,alt)]
assert all(g-a==y-b for a,g,y,b in zip(A,G,alt,changed))
assert A[0]==changed[0] and G[0]==alt[0]
print('T unchanged as polynomials. Integrated A and G unchanged',A[0],G[0])
