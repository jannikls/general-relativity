import random,sys
rng=random.Random(310299+int(sys.argv[1]))
tasks=[]
# integer beta units 1/10000, each panel has an even number of steps
grids={(2,4):[(0,10000,20),(10000,26000,64)],(3,4):[(0,40000,32),(40000,60000,40)],
       (1,4):[(0,8000,32),(8000,13000,40)],(2,5):[(0,14000,28),(14000,16000,16),(16000,16600,24),(16600,20000,34)]}
for (N,d),panels in grids.items():
 for b in sorted(set(i for lo,hi,n in panels for i in range(lo,hi+1,(hi-lo)//n))):
  for L,t in [(2,1),(2,2),(4,2),(4,4)]:
   if not b:continue
   for rep in range(8):
    m=(600 if N==3 or d==5 else 1200) if L==4 else 2400
    if b<panels[0][1]*.8:m//=2
    m*=int(sys.argv[1])
    if d==5 and L==4 and t==4 and 15900<=b<=16600:m*=4
    w=max(100,m//3)
    tasks.append([N,d,L,t,b,rep,w,m,rng.getrandbits(63)])
rng.shuffle(tasks)
for row in tasks: print(*row)
