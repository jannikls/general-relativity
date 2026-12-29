if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Reconstruct the physical cover, stitching and printed lower bounds in integer units."""
from inputs import target
import re
from fractions import Fraction as Q
def check(ok,why):
    if not ok: raise ArithmeticError(why)
def pair(tok,digits):
    a,b,p=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',tok).groups())
    check(p==digits and a<=b,tok)
    return (a,b)
def rat(tok):
    digits=int(tok.split('e-')[-1])
    return tuple(Q(i,10**digits) for i in pair(tok,digits))
def margin(x,y):
    # Every point of x's solution enclosure must fit EVERY possible center y.
    return min(rad-max(abs(x[k+2][0]-y[k][1]),abs(x[k+2][1]-y[k][0]))
               for k,rad in enumerate([6250000,781250]))
def verify():
    dims=[(256,8),(1024,8),(1024,16)]
    limits=[(103500000,101000000,101900000),(56600000,100100000,100300000),(73400000,100200000,100300000)]
    tables=[{}, {}, {}]
    for path in ['curves.txt','rotated.txt']:
        for line in (target/path).read_text().splitlines():
            fields=line.split()
            f,i,n,j,m=map(int,fields[:5])
            check(0<=f<3 and (f==2)==(path=='rotated.txt') and (n,m)==dims[f] and 0<=i<n and 0<=j<m,'indices')
            check(len(fields)==11+3*(j==m-1) and (i,j) not in tables[f],'shape')
            box=[pair(z,8) for z in fields[5:11]]+[pair(z,9) for z in fields[11:]]
            check(margin(box,box)>0 and box[2][0]>50000000,'self containment')
            tables[f][i,j]=box
    total=0
    for f,((n,m),tbl) in enumerate(zip(dims,tables)):
        check(len(tbl)==n*m,'holes')
        for axis,count,lo,hi in [('geometry',n,*((Q(0),Q(9,20)) if f==0 else (Q(1,256),Q(1,16)))),('beta',m,Q(0),Q(1,2))]:
            last=lo
            for i in range(count):
                check(lo+(hi-lo)*i/count==last,axis)
                last=lo+(hi-lo)*(i+1)/count
            check(last==hi,axis)
        edges=0;least=781250
        for (i,j),box in tbl.items():
            for idx in [(i+1,j),(i,j+1)]:
                if idx not in tbl:continue
                other=tbl[idx]
                edges+=1
                least=min(least,margin(box,other),margin(other,box))
        check(edges==(n-1)*m+n*(m-1) and least>590000,'seam')
        total+=edges
        values=[min(row[k][0] for row in tbl.values() if len(row)>k) for k in [4,5,8]]
        check(all(value>low for value,low in zip(values,limits[f])),'Table A')
        print('family',f,'boxes',len(tbl),'edges',edges,'minimum spare (1e-8)',least,'min slope, T, T* (1e-8,1e-8,1e-9)',*values)
    for f in (1,2):
        # Intersection a=0 or 3/8 at epsilon=1/64. Compare every overlapping beta panel.
        idx=(Q(3*(f-1),8)/Q(9,20))*256
        jdx=(Q(1,64)-Q(1,256))/Q(15,256)*1024
        least=781250
        for i in range(8):
            for j in range(dims[f][1]):
                if max(Q(i,8),Q(j,dims[f][1]))>min(Q(i+1,8),Q(j+1,dims[f][1])):continue
                x,y=tables[0][int(idx),i],tables[f][int(jdx),j]
                least=min(least,margin(x,y),margin(y,x))
        check(least>0,'intersection')
        print('geometry overlap 0 and',f,'spare (1e-8)',least)
    locations=[[(0,0),(1,204)],[(0,213),(2,204)],[(1,0)],[(2,0)],[(1,1023)],[(2,1023)],[(0,255)]]
    anchors=(target/'precision.txt').read_text().splitlines()
    check(len(anchors)==7,'anchors')
    for num,line in enumerate(anchors):
        i,*fields=line.split()
        check(int(i)==num,'anchor order')
        mass,t,ratio,s,u,l,co,counter=map(rat,fields)
        check(all(z[1]-z[0]==Q(1,10**44) for z in (mass,t)) and t[0]>1 and min(co[0],counter[0])>0,'anchor widths')
        for f,ix in locations[num]:
            edge=tables[f][ix,dims[f][1]-1]
            for k,(z,radius) in enumerate([(u,Q(1,16)),(l,Q(1,128))]):
                check(max(abs(val-Q(c,10**8)) for val in z for c in edge[k])<radius,'anchor box')
            for k,z in enumerate([mass,ratio,t]):
                p,q=edge[6+k]
                check(Q(p,10**9)<z[0]<=z[1]<Q(q,10**9),'anchor result')
    wrong=list(tables[0][1,0])
    wrong[1]=tuple(q+781250*2 for q in wrong[1])
    check(margin(tables[0][0,0],wrong)<0,'bad seam accepted')
    print('PASS 26624 boxes',total,'shared edges in both directions, 7 anchors, displaced seam rejected')
if __name__=='__main__':verify()
