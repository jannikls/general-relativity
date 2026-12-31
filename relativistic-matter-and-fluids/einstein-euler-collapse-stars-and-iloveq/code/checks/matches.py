"""Re-establish signs and estimate actual common-deformability roots independently."""
from precision import surface,parse,R,ctx
ctx.prec=480
results={}
for row in open('certificates.txt'):
    if not row.startswith('match'): continue
    _,i,t,box,l,r,*obs=row.split()
    i,t=int(i),int(t)
    a,b=parse(box)
    # Strictly inside the printed box. Do not equate its outward-rounded borders with C++ seeds.
    a,b=a+R('8e-68'),b-R('8e-68')
    left,right=[surface(i,x,degree=94,goal=84)[0] for x in (a,b)]
    u,v=left[3]-t,right[3]-t
    assert u>0>v
    root=a+(b-a)*u/(u-v)
    assert a<root<b
    print(i/2,t,'residuals',u.str(12),v.str(12),'sigma',root.str(78),'cs2',((i+2)*root/i).str(10))
    estimates=[x+(y-x)*u/(u-v) for x,y in zip(left,right)]
    for ref,estimate in zip(obs,estimates):
        low,high=parse(ref)
        assert low<estimate<high
    results[i,t]=estimates
for t,n in [(1000,5),(1000,3),(100000,5)]:
    group=[results[i,t] for i in range(1,n+1)]
    for j in (2,4):
        col=[x[j] for x in group]
        print(t,n,'I' if j==2 else 'Q','pct',(100*(max(col)/min(col)-1)).str(47))
print('PASS independent opposite signs on narrower numerical brackets (no validated truncation).')
