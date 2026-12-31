"""Matrix Frobenius recurrence, with a second residual check using differential equations."""
from reduce import S,b,s,lam,P,r,L,odd
fac=1-lam**2
def blocks(t,l):
    n=t+1
    F=l*(l+1)
    def g(b,s): return (b+s)*n*(n-1)-b*n-2*s
    def m(b,s): return s*t*(t+1)+b*t**2
    a=4*lam*P*t
    d=4*lam*t/3
    J=b*s*(3+n-n*(n-1))
    K=-b*s*t*t
    return (S.Matrix([[g(b,s),4,0,0],[F*P,m(b,s),0,a],[0,0,g(s,b),4*P],[0,d,F,m(s,b)]]),
            S.Matrix([[J,0,0,0],[0,K,0,-s*a],[0,0,J,0],[0,-b*d,0,K]]))
def solve(l):
    N=2*l+1
    C=[S.eye(4)]
    for k in range(1,N+1):
        U=blocks(l-k+1,l)[0]*C[-1]
        if k>1: U+=blocks(l-k+2,l)[1]*C[-2]
        if k==N: return C,(-U/N).applyfunc(S.expand)
        C.append((-U/(k*(N-k))).applyfunc(S.expand))
def fields(C,l):
    return S.diag(r,1,r,1)*sum((r**(l-j)*x for j,x in enumerate(C)),S.zeros(4))
def certify(l,C,B):
    N=2*l+1
    Z=fields(C,l)
    # Differentiate the whole truncated expansion, including logarithms
    X=Z+S.log(r)*fields([S.zeros(4)]*N+[B],l)
    for j in range(4):
        for i,e in enumerate(odd(*X[:,j])):
            polynomial=S.expand(e.subs(L,l*(l+1)))
            top=l+2+(i%2==0)
            for k in range(N+1):
                assert polynomial.coeff(r,top-k)==0,(i,j,k)
    if l>=2:
        for sign in (-1,1):
            W=Z.subs(lam,sign).applyfunc(S.factor)
            for j in range(4):
                assert all(S.cancel(e.subs({L:l*(l+1),lam:sign}))==0 for e in odd(*W[:,j]))
                for i in [2,3]:
                    assert S.cancel(W[i,j].subs(r,b))==0
                for i in [0,1]:
                    assert S.cancel(W[i,j].subs(r,s))==0
            if sign==1: print('complete unit-source basis at +1', W.tolist(),file=modes)
        print('both signs: 4 exact cap-compatible Laurent columns each')
def export(l,B):
    nonzero=0
    G=S.Poly(0,b,s,lam,domain='QQ')
    for i in range(4):
        for j in range(4):
            x=S.Poly(B[i,j],b,s,lam,domain='QQ')
            y=x.exquo(S.Poly(fac,b,s,lam,domain='QQ'))
            G=G.gcd(x)
            nonzero+=int(bool(x))
            print(l,i,j,str(S.factor(y.as_expr())),sep='\t',file=table)
            for (u,v,w),a in y.terms():
                if a: print(l,i,j,u,v,w,a.p,a.q,file=sparse)
    print('entries',16,'nonzero',nonzero,'GCD over QQ[b,s,lam]',S.factor(G.as_expr()))
    assert G.degree(lam)==2
if __name__=='__main__':
    with open('quotients.tsv','w') as table,open('coefficients.dat','w') as sparse,open('cap.txt','w') as modes:
        print('ell','row','column','beta/(1-lam**2)',file=table,sep='\t')
        for l in range(1,6):
            print('ell',l)
            C,B=solve(l)
            if l==2: assert S.expand(B[0,0]+3*b**3*s**2*fac/20)==0
            export(l,B)
            print('ell',l,file=modes)
            certify(l,C,B)
            print('differentiated residuals through resonance including log OK')
