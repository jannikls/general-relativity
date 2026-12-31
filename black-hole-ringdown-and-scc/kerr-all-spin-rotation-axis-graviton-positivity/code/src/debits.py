"""Resum loss terms separately from ledger.py, export each contribution in 10^-15 units."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from ledger import *
def lift(z):
    n=int(hi(z*10**15).ceil().unique_fmpz())
    assert n>=0 and arb(n)>=hi(z*10**15)
    return n
def emit(i,fine,idx,x,y,A,B):
    print(i,int(fine),idx,lift(A),lift(B))
sets={}
for i,f,row in records():
    sets.setdefault((i,f),[]).append(row)
with open('gain.txt') as ff:
    for (i,f),rows in sets.items():
        a,b=map(rat,CELLS[i]);beg=rat(rows[0][2]);end=rat(rows[-1][3])
        emit(i,f,-1,0,0,low(a,b,True),low(a,b,False))
        j=0
        for x,y in rest(arb(1)/50,beg,1.1):
            emit(i,f,-2,x,y,band(a,b,x,y,True)*(y-x),band(a,b,x,y,False)*(y-x))
        for _,_,x,y,*_ in rows:
            x,y=rat(x),rat(y)
            r=next(ff).split()
            # This flag may be true even if positive credit is rounded to zero.
            use=r[0]!='fail' and float(r[0])>0
            emit(i,f,j,x,y,band(a,b,x,y,True,use)*(y-x),band(a,b,x,y,False)*(y-x));j+=1
        for x,y in rest(end,arb(30),1.2):
            emit(i,f,-3,x,y,band(a,b,x,y,True)*(y-x),band(a,b,x,y,False)*(y-x))
        emit(i,f,-4,0,0,arb('1e-40'),arb('1e-40'))
    assert not ff.read()
