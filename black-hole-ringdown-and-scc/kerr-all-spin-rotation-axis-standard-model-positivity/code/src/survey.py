if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import re
def ns(s):return list(map(int,re.findall('[0-9]+',s)))
def lines(name):return open("lean/"+name+".lean").read().splitlines()
def stats(name,data):
 print(name,len(data),'worst (5,4,index,G-P,W)',min(data),'five failures',sum(i[0]<=0 for i in data),'four failures',sum(i[1]<=0 for i in data))
 for i in data:
  if i[0]<=0:print(*i)
def rec(n,g,w):return (g-5*w,g-4*w,n,g,w)
for name in ['Ledger','PhotonTable','RealTable','Extension','Budget']:
 data=[]
 for i,s in enumerate(lines(name)):
  if name=='Ledger' and s.startswith('def c') and ': Cell' in s:
   b,h,d,p,w=ns(lines(name)[i+1]);data.append(rec(ns(s)[0],b+h-d-p,w))
  if name=='PhotonTable' and s.startswith('def entry') and ': Row' in s:
   k,b,h,d,o,p,w,_,_=ns(s)
   if k%5==3:data.append(rec(k,b+h-d-p,w))
  if name=='RealTable' and '⟨' in s and len(ns(s))==9 and ']' in s:
   g,d,h,r,t,p,w,*_=ns(s);data.append(rec(i,g-d-h-r-t-p,w))
  if name in ['Extension','Budget'] and '⟨⟨' in s and len(ns(s))==20:
   a=ns(s);data.append(rec(a[0],a[9]-sum(a[10:14]),sum(a[14:18])))
 if data:stats(name,data)
