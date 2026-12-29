if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Finite-volume diagnostics and closed-box adjacency checks. Standard library only."""
import csv, math, re, statistics
from collections import defaultdict
from pathlib import Path
from math import log, sin, cos, sqrt

def check(ok,why):
    if not ok: raise ValueError(why)
def interval(s):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s)
    lo,hi,p=map(int,m.groups())
    check(lo<=hi,'interval order')
    return lo/10**p,hi/10**p

def panels(files):
    data={}
    for file in files:
        for line in Path(file).read_text().splitlines():
            f,i,n,j,m,*v=line.split()
            f,i,n,j,m=map(int,(f,i,n,j,m))
            key=f,i,j
            check(key not in data and 0<=i<n and 0<=j<m,'repeated or invalid panel')
            check((n,m)==[(256,8),(1024,8),(1024,16)][f] and len(v)==6+3*(j==m-1),'panel dimensions')
            row=list(map(interval,v))
            x,y,U,V,S,T=row[:6]
            check(S[0]>.25 and T[0]>.5 and U[0]>.5,'tube')
            data[key]=row
    for f in range(1+max(k[0] for k in data)):
        n,m=[(256,8),(1024,8),(1024,16)][f]
        a=[data[f,i,j] for i in range(n) for j in range(m)]
        margin=1
        for i in range(n):
            for j in range(m):
                row=data[f,i,j]
                for k,l in [(i,j),(i+1,j),(i,j+1)]:
                    if k==n or l==m:continue
                    other=data[f,k,l]
                    for r,rad in enumerate([1/16,1/128]):
                        for t,z in [(row,other),(other,row)]:
                            margin=min(margin,rad-max(abs(u-h) for u in t[r+2] for h in z[r]))
        check(margin>1e-6,'common zero in uniqueness box')
        print('family',f,'boxes',len(a),'seam margin',round(margin,8),
              'min slope',min(x[4][0] for x in a),'min T',min(x[5][0] for x in a),
              'min T crossing',min(x[8][0] for x in a if len(x)==9))
        print('first and last crossing',data[f,0,m-1][6:],data[f,n-1,m-1][6:])
    return data

def evolution():
    end=defaultdict(list)
    ray=defaultdict(list)
    with open('evolution.csv') as fp:
        for row in csv.reader(fp):
            kind,i,*values=row
            i=int(i)
            vals=list(map(float,values))
            check(all(map(math.isfinite,vals)) and kind in ('end','ray'),'evolution')
            (end if kind=='end' else ray)[i].append([kind,i,*vals])
    return end,ray

def modulation(v,mu):
    k=.12
    if mu==0:return 1/k
    return .5/k-.5*(k*cos(2*mu*v)+2*mu*sin(2*mu*v))/(k*k+4*mu*mu)
def corrected(row,mu):
    v=row[2]
    return log(row[6])+(5/3 if mu else 11/3)*log(v)-log(modulation(v,mu))
def slope(xs,ys):
    t=statistics.mean(xs)
    return sum((x-t)*y for x,y in zip(xs,ys))/sum((x-t)**2 for x in xs)
def stats():
    end,ray=evolution()
    check(len(end)==len(ray)==26,'cases')
    results=['id,mu,Lambda,mass,rel_mass_step,order_mass,order_radius,Cu,Cv,slope_half,slope_corrected,rms_log,late_rate_turns']
    for i in range(26):
        rows=end[i]
        check(len(rows)==3 and len(ray[i])==(201 if i<14 else 937),'missing grid')
        a,b,c=rows
        check(a[2]==2*b[2]==4*c[2] and a[3]==2*b[3]==4*c[3],'mesh')
        check(all(u[16]>.5 and u[7]>0 for u in rows),'radius and mass')
        check(a[10]<b[10]<c[10] and a[11]<b[11]<c[11],'constraints')
        check(a[7]==ray[i][-1][6],'final mass')
        if i in (12,13):check(a[13]<5e-6,'control')
        def order(k):
            return math.log2(abs((c[k]-b[k])/(b[k]-a[k]))) if b[k]!=a[k] and b[k]!=c[k] else None
        mu=a[18]
        tail=ray[i][len(ray[i])//2:]
        turns=sum(x[7]*y[7]<=0 for x,y in zip(tail,tail[1:]))
        rel=abs(b[7]/a[7]-1)
        if i>=14:
            v=[x[2] for x in tail]
            y=[corrected(x,mu) for x in tail]
            fit=slope(v,y)
            rms=statistics.pstdev(t-.12*x for x,t in zip(v,y))
            check(abs(fit-.12)<.001,'corrected rate')
        else:fit=rms=None
        results.append(','.join('' if k is None else f'{k:.9g}' for k in
            [i,mu,a[19],a[7],rel,order(7),order(5),a[10],a[11],a[12],fit,rms,turns]))
    return '\n'.join(results)+'\n'
if __name__=='__main__':
    panels(['curves.txt']+(['rotated.txt'] if Path('rotated.txt').exists() else []))
    text=stats()
    print(text)
    check(text==Path('rates.csv').read_text(),'rate comparison')
