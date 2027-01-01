"""Upgrade the comparison code's finite-frequency sample check to two formal indeterminates."""
import os
os.chdir('scratch')
src=open('bondi.py').read().split('rows=[]')[0]
src=src.replace('from fractions import Fraction as F','''from sympy.polys.fields import field
K0,alpha,beta=field("a,b",sp.QQ)
def F(n,d=1):
 return K0(n)/K0(d)''').replace('(int,F)','(int,type(alpha))')
exec(src)
P,m1,m2=Delta(alpha,beta)
q=bil(Qs,jets(m1),jets(m2));tot=P+q
for k in sorted(tot):
 if k>0:
  assert tot[k]==0
  print('r power',k,'Delta',P.get(k,0),'Q',q.get(k,0),'PASS')
a,b=alpha,beta
c=tot[0];offset=(-(a*b)/(a+b)+a+b)/180
assert c-offset==11*(a+b)/120+a*b/1080-(a+b)**2/45-a*b*(a+b)/1620+a*b/(a+b)/180
print('constant before offset',c,'PASS identity over QQ(a,b), offset convention as supplied')
