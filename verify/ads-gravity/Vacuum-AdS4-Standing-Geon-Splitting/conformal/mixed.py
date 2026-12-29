if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Phase 2. Only target data read here are tensor.tsv rows, after computing."""
from charges import *
from pathlib import Path
from itertools import combinations
@cache(None)
def mode(name):
    pol=name[1];l=int(name[2]);sig=1 if name[0]=='+' else -1
    n=sig*(l+1+(pol=='A'))
    # phase conventions of RW. Use T=-it throughout this test.
    if pol=='P':
        v,_=solve(l,n,'p',1,[],height=0,top=l+4,low=0,free=True,omega=1) if l==2 else (None,None)
        if l==3:
            v=wave(l,n,pol.lower())
        factor=Q(l*(l+1)//2+l+1)/bdry(v[2],1).a.leading_coefficient()
        v=[u*factor for u in v]
        # fast() derivative is 3*f. Evaluate on f=+/-1 and correct T terms for n.
        m=rw(l,0,n,pol.lower(),v)
        F=-bdry(v[2],1)*Q(1,2)
        E=-sum((L(X**h*r)*Q(i,2) for (b,i,h,_,_,_),r in v[3].terms().items() if b==0),zero)
        G=(E+n*F)*Q(1,3)
        y=L(Y(l,0),j=n)
        U=[G*c*c*c*L(1,l)*y,F*c*c*L(1,l+1)*y,F*Q(1,3)*c*c*c*L(1,l)*w*y.deriv(2),zero]
    else:
        v=wave(l,n,pol.lower())
        factor=Q(sig)/sum(r for (b,i,h,_,_,_),r in v[1].terms().items() if not b and i==l+2)
        m=rw(l,0,n,pol.lower(),[u*factor for u in v])
        U=[zero,zero,zero,-L(Q(sig,3),l-1,j=n)*c*c*c*Y(l,0).derivative(3)]
    for i,j in ij:
        m[i,j]=(m[i,j]+U[i].deriv(j)*bg[i,i]+U[j].deriv(i)*bg[j,j]+
            (bg[i,j]*2*s*F*c*L(1,l+1)*y+bg[i,j].deriv(1)*U[1]+bg[i,j].deriv(2)*U[2] if pol=='P' and i==j else zero)).red(True)
    assert not any(ein([m],1,1)[0][1].values())
    return m
def basis(l,n,pol,order):
    for a in range(4 if pol=='p' and l>1 else (3 if pol=='p' and l==1 else 2)):
        if l==1 and pol=='p' and a==2:a=3
        if l==1 and pol=='a' and a==1:continue
        odd=int(a==(3 if pol=='p' else 1))
        if not n and pol=='p' and odd:continue
        for h in range(order):
            b=(order+odd+h)%2
            for i in range(-l-3,9*order+1):
                if (i+h+odd+l+(pol=='a'))%2:continue
                yield a,b,i,h
def wave(l,n,pol,rhs=None):
    order=1 if rhs is None else 2
    key=list(basis(l,n,pol,order))
    cols=[col(l,n,pol,*k,1) for k in key]
    vals=lin(cols,rows(rhs or []),rhs is None)
    if vals is None:raise ArithmeticError((l,n,pol))
    out=[zero]*(4 if pol=='p' else 2)
    for (a,b,i,h),r in zip(key,vals):
        if r:out[a]+=L(C**b*X**h*r,i)
    return out
@cache(None)
def quad(modes):
    h=plus(*map(mode,modes))
    F=ein([h],2,1)[0][2]
    parts=[]
    for (l,m,n,pol),u in project(F).items():
        v=wave(l,n,pol,u)
        parts.append(rw(l,m,n,pol,v))
    b=plus(*parts)
    assert not any(ein([h,b],2,1)[0][2].values())
    return b
@cache(None)
def cubic(modes):
    h=plus(*map(mode,modes))
    if len(modes)==3:
        b=plus(*(quad(p) for p in combinations(modes,2)),*(scale(quad((p,)),-1) for p in modes))
    else:b=quad(modes)
    return ein([h,b],3,1)[0][3]
def test(out,ins):
    a=mode('+'+out);bar=mode('-'+out)
    omega=int(out[1])+1+int(out[0]=='A')
    plus1=ein([a],1,Q(omega+1,omega))[0][1]
    minus1=ein([a],1,Q(omega-1,omega))[0][1]
    N=avg(pair(bar,plus(minus1,scale(plus1,-1))))[0]
    # sphere average and central difference each introduce 1/2
    R=plus(*(scale(cubic(tuple(sorted(p))),(-1)**(3-k)) for k in [1,2,3] for p in combinations(ins,k)))
    T=avg(pair(bar,R))[0]*2/N
    if len(set(ins))==2:T/=2
    return N,T
def main():
    calc={}
    for left,right in [('A2','P2'),('P2','A2'),('A2','P3'),('P3','A2')]:
        for ins in [['+'+left,'+'+right,'-'+right]]+([['+'+right,'+'+right,'-'+left]] if 'P3' in (left,right) else []):
            result=test(left,ins)
            print(left,ins,result,flush=True)
            calc[left,tuple(sorted(ins))]=result
    table=Path('../cubic/tensor.tsv').read_text().splitlines()
    rows=[line.split() for line in table if line.startswith('T\t')]
    assert len(rows)==11218 and sum(Q(r[-1])!=0 for r in rows)==8448
    for r in rows:
        if not all(x.endswith('.0.0') for x in r[1:5]):continue
        key=r[1][:-4],tuple(sorted(x[:-4] for x in r[2:5]))
        if key in calc:
            assert calc.pop(key)==tuple(map(Q,r[-2:])),r
            print('PASS',*r)
    assert not calc
if __name__=='__main__':main()
