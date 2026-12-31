low=[22,25,28,31,34,37,40,43,46,49,52,55]
def left(m):return min(290,22*m+3)
def cells():
 for a,b in [(3740,4280),(4280,4800)]:
  for i in range(8):yield a+(b-a)*i//8,(a+(b-a)*(i+1)//8)+1
if __name__=='__main__':
 for s in [1,2]:
  for a,b in cells():
   for l,h in [(0,40),(40,120),(120,240),(240,480),(480,1000),(1000,2000)]:
    print(s,a,b,l,h,*low,*map(left,range(1,13)))
