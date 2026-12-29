"""Read the three tables directly from Lean. Compare integer coefficient grids and tree labels."""
import ast,base64,json,re,zlib
from fractions import Fraction as Q
from pathlib import Path
src=Path(__file__).resolve().parents[2]/"lean/KdsAll"
chart=(src/'ChartPolynomials.lean').read_text()
def physical(n,x,c):
 d=1+x+c
 D=((1+x+c)**2+1+x**2+c**2)/2
 j=(x+d)*(c-1)+3*(1+d)*(c-x)
 H=d*(2*d-c)+x
 if n==0:
  return 9*(5*D-j)*d*d*(D*(2*x+d+x*d)-(1+x+2*d)*x*c)-50*x*c*(1+d)**2*(x+d)**2*(c+d)
 if n==1: return D**3*H**2-4*x*c*d*(x+d)**2*(1+d)**2*(c+d)**2
 return 5*(1+x)*D**2*H-24*x*c*d*(x+d)**2*(c+d)
total=0
for name,n,a,b,off,near in [('eventNear',0,8,7,2,True),('eventFar',0,8,7,2,False),('bendF',1,10,10,0,False),('bendNear',2,7,6,1,True),('bendFar',2,7,6,1,False)]:
 tab=ast.literal_eval(chart.split('def '+name+' :',1)[1].split(':=',1)[1].split('theorem',1)[0].strip())
 assert len(tab)==a+1 and all(len(row)==b+1 for row in tab)
 assert all(type(z)==int and z>0 for row in tab for z in row)
 for u in range(a+1):
  for v in range(b+1):
   x=Q(u,1+u)
   y=Q(off*v,1+v) if near else Q(off+v)
   actual=physical(n,x,1+y)*(1+u)**a*((1+v)**b if near else 1)
   tested=sum(yij*u**i*v**j for i,row in enumerate(tab) for j,yij in enumerate(row))
   assert actual==tested,(name,u,v)
 total+=(a+1)*(b+1)
 print(name,(a,b),'minimum',min(map(min,tab)),'sum',sum(map(sum,tab)))
assert total==377
print('PASS 377 exact grid identities')
t={'p':bytes([1]),'b':bytes([2])}
for name,body in re.findall(r'^def (\w+) : Oct := oct (.*)$',(src/'Trees.lean').read_text(),re.M):
 assert name not in t and len(body.split())==8
 t[name]=bytes([0])+b''.join(t[x] for x in body.split())
assert len(t)==445
forest=json.loads((Path(__file__).resolve().parents[1]/"cover/forest.json").read_text())
for i in range(3):
    root=bytes([0])+b"".join(zlib.decompress(base64.b64decode(r["tree"])) for r in forest[i*8:i*8+8])
    assert root==t["chart"+str(i)]
print("PASS all chart roots, child positions and labels")
