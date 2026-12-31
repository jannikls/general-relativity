from chain import *
import points, scatter, csv
spins=sorted(set(list(range(840000,961000,2500))+[897667,897000,896000,898000,899000,901000,902000,903000,904000]))
def path(n):
    rows=list(csv.reader(open(ROOT/f'path{n}.csv')))
    assert all(int(x[3])==n and len(x)==17 for x in rows)
    return rows
def sample(k,den=10**6):
    ctx.prec=840
    a=R(k)/den
    result=[]
    for n in (5,6):
        row=next(x for x in path(n) if int(x[0])<=k*(scale//den)<=int(x[1]))
        ctx.prec=128
        B=readrow(row)
        ctx.prec=840
        w,A=center(B,a)
        W,H,g=points.point(w.mid(),A.mid(),C(a),n)
        assert abs(W-w)<B[8] and abs(H-A-B[7]*(W-w))<B[9]
        v=scatter.factor(W,H,C(a),g)
        assert v.rad()<R('1e-8'),v
        result.extend([W,v])
    w,f,v,h=result
    return [k,*[u.str(16) for x in [w,v,f,h,f+h] for u in [x.real,x.imag,abs(x)]],abs(w-v).str(16)]
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(8) as p:
        for x in p.imap(sample,spins):print(*x,sep=',',flush=True)
