import sys
def count(M):
 for i,k in [(13,22),(14,20),(15,19),(16,18),(18,14),(20,12),(22,11),(26,10),(34,8),(44,7),(62,6),(90,5),(132,4),(198,3),(310,2),(548,1)]: 
  if M<=i:return k
 return 0
def groups(a,b):
 for h in [1,2]:
  M=12+h
  while M<4001:
   k=count(M)
   F=M if M<25 else min(3998+h,M+2*max(1,M//(14 if M<180 else 23 if M<750 else 14)))
   while F>M and count(F)!=k:F-=2
   span=min(M*20//10,37 if M<50 else 43 if M<170 else 49 if M<750 else 54)
   end=max(k,4 if M<170 else 3 if M<400 else 2 if M<800 else 1 if M<1600 else 0)
   for j in range(k,end+1):
    K=j if j<end else -1
    n,N=(34,1792)if j==0 else (27,1248) if j==1 else (22,800) if j==2 else (18,560) if j==3 else (20,416) if j<7 else (25,360)
    if K<0 and M>=200:n,N=(17,704) if M<750 else (18,1200)
    yield a,b,M,F,j,K,n,N,span
   M=F+2
  yield a,b,M,0,0,-1,18,1512,58
if __name__=='__main__':
 for r in groups(*map(int,sys.argv[1:])):print(*r)
