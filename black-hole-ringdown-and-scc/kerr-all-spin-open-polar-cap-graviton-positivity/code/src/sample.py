"""One representative k=0 gain tile for each REAL spin cell."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
import sys
spins=[0,2000,2500,3200,4000,5000,6500,8000,10000,13000,17000,22000,28000,35000,42000,46000,50000]
rows=[tuple(map(int,l.split())) for l in open('data/gain.rows')]
with open('results/check'+sys.argv[1]+'.ids','w') as ids:
 for i,(l,h) in enumerate(zip(spins,spins[1:])):
  u=400000+40000*i if i<5 else 600000+50000*(i-5)
  index=next(j for j,r in enumerate(rows) if r[0]<=l and h<=r[1] and r[2]==u and r[4]==0 and r[-1]==0)
  print(*rows[index]);print(index,l,h,file=ids)
