"""Interval proofs of a subset of folds from scan.py, plus the full Jacobian."""
if not __debug__: raise RuntimeError("Run without -O")
from cusp import arb,arb_mat,cross,dot,jets,col,csv,ctx

def test(a,p,e,x):
    o,u,g,c,r=jets(a,[p,e,x],2)
    J=[v.d for v in o]
    n=cross(*J[:2])
    det=dot(n,J[2])
    return det,n,J,u,c,r,g

def certify(row):
    a,e,x,p=map(arb,row)
    for _ in range(10):
        d,*_=test(a,p,e,x)
        delta=d.v/d.d[0]
        p=(p-delta).mid()
        if abs(delta)<arb('1e-70'):break
    d0,*_=test(a,p,e,x)
    R=arb('1e-66')
    b=p+arb(0,R)
    d,n,J,u,c,r,g=test(a,b,e,x)
    assert abs(d0.v/d.d[0])<R/2 and not n[1].v.contains(0)
    v=col([k.v/n[1].v for k in n])
    w=dot(d.d,v.entries())
    A=arb_mat([[z.v for z in row] for row in J])
    B=arb_mat([[z.v for z in q.d] for q in c])
    U=arb_mat([[z.v for z in q.d] for q in u])
    H=B.inv()
    M=A*H
    assert all(z.contains(0) for z in (M*(B*v)).entries())
    assert not w.contains(0) and U.det()>0 and not B.det().contains(0),(row,w,U.det(),B.det())
    ra,rp,r3,r4=[z.v.v for z in r]
    E,L,Q=[z.v.v for z in c]
    assert b>0 and 0<e<1 and 0<abs(x)<1 and 0<E<1 and L*x>0 and Q>0
    assert g.v.v>0 and E*(rp**2+a*a)>a*L
    assert ra>rp>r3>1+(1-a*a).sqrt()>1>r4>0
    return row[:3]+[z.str(20) for z in (b,w,*v.entries(),B.det(),U.det(),*(B*v).entries(),*M.entries())]

def run():
    ctx.dps=152
    with open('candidates.csv') as f:
        rows=list(csv.reader(f))[1:]
    with open('folds.csv','w') as f:
        wr=csv.writer(f)
        wr.writerow('a e x p directional_det vp ve vx detH detUpex vE vL vQ'.split()+[f'd{i}_d{k}' for i in ('Or','Ot','Op') for k in ('E','L','Q')])
        selected=[r for r in rows if float(r[2]) in (-.999,-.6,-.05,.05,.6,.8,.85,.88,.92,.999)
                  and float(r[1]) in (.005,.04,.055,.06,.08,.1,.15,.25,.4)]
        for row in selected:wr.writerow(certify(row))
    assert len(set(r[0] for r in selected))==19
    print(len(selected),'certified folds')
if __name__=='__main__':run()
