"""Cartan connection one-forms and the curvature operator on bivectors.
No project modules. The coefficient check uses an independent off-shell jet ring."""
from itertools import product,combinations
def require(test,*context):
    if not test: raise ArithmeticError(context)
def dot(a,b):return sum(u*v for u,v in zip(a,b,strict=True))
def cartan(x,h,w):
    # de^i=h_i e^0 ^ e^i - x_i e^j ^ e^k at V=1
    zero=h[0]*0
    S=sum(h)
    dh=[a-S*b for a,b in zip(w,h)]
    dx=[(2*b-S)*a for a,b in zip(x,h)]
    pairs=list(combinations(range(4),2))
    eta=(-1,1,1,1)
    omega={}
    cyc={}
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        cyc[i+1]=(j+1,k+1)
        omega[0,i+1]=omega[i+1,0]=(h[i],dh[i],i+1)
        a,b=[(v[k]-v[i]-v[j])/2 for v in (x,dx)]
        omega[i+1,j+1]=(a,b,k+1)
        omega[j+1,i+1]=(-a,-b,k+1)
    def wedge(i,j,k,l):return int((i,j)==(k,l))-int((j,i)==(k,l))
    # lower curvature forms d omega + omega wedge omega
    R={}
    for i,j in pairs:
        f,df,s=omega[i,j]
        for k,l in pairs:
            o=(df+f*h[s-1])*wedge(0,s,k,l)-f*x[s-1]*wedge(*cyc[s],k,l)
            for m in set(range(4))-{i,j}:
                u,_,a=omega[i,m]; v,_,b=omega[m,j]
                o+=u*v*wedge(a,b,k,l)
            R[i,j,k,l]=R[j,i,l,k]=eta[i]*o
            R[i,j,l,k]=R[j,i,k,l]=-eta[i]*o
    diag=[sum(eta[a]*R.get((a,b,a,b),zero) for a in range(4)) for b in range(4)]
    scalar=dot(diag,eta)
    sch=[(e*t-scalar/6)/2 for e,t in zip(eta,diag)]
    C=[[eta[c]*eta[d]*R[a,b,c,d]-(sch[a]+sch[b] if (a,b)==(c,d) else zero)
        for c,d in pairs] for a,b in pairs]
    def mul(A,B):return [[dot(row,col) for col in zip(*B)] for row in A]
    def tr(A):return sum(row[i] for i,row in enumerate(A))
    def eps(t):
        if len(set(t))!=4:return 0
        return (-1)**sum(i>j for n,i in enumerate(t) for j in t[n+1:])
    star=[[eps(ab+(c,d))*eta[c]*eta[d] for c,d in pairs] for ab in pairs]
    T=mul(C,C)
    return scalar,4*tr(T),4*tr(mul(star,T)),8*tr(mul(C,T))
def main():
    import flint,json,platform
    from flint import fmpq as Q,fmpq_mpoly_ctx as ctx
    flint.ctx.threads=1
    print('linux-a',flint.__version__)
    ring=ctx.get(tuple(i+str(n) for i in 'xvwjk' for n in range(3)))
    gens=ring.gens()
    x,v,w,j,k=[gens[a:a+3] for a in range(0,15,3)]
    sc,X,Y,J=cartan(x,v,w)
    S=sum(v)
    # recover intrinsic Ricci via the scalar curvature derivative
    U=sc-2*sum(w)+S**2-dot(v,v)
    r=[U-x[i]*U.derivative(i) for i in range(3)]
    require(U==sum(x)**2/2-dot(x,x),U)
    print("R3",U,"Ricci",*r)
    weights=[2*a*b for a,b in zip(x,v)]+list(w+j+k)
    def deriv(f):return sum(t*f.derivative(i) for i,t in enumerate(weights))
    def read(name):
        with open('evidence/'+name+'.json') as f:return json.load(f)
    def match(f,ref,size):
        terms={}
        for key,rows in ref.items():
            for row in rows:
                a=tuple(map(int,key.split(',')))+tuple(row[:-1])
                require(len(a)==size and a not in terms and Q(row[-1])!=0,a)
                terms[a]=Q(row[-1])
        require(f.to_dict()=={a+(0,)*(15-size):b for a,b in terms.items()},len(terms))
        return len(terms)
    act,force=read('walls'),read('forces')
    grw=[-t for t in r]
    grj=[deriv(t) for t in grw]
    grk=[deriv(t).compose(*(x+v+tuple(grw)+j+k)) for t in grj]
    jet=x+v+tuple(grw+grj+grk)
    total=0; forces=0
    for op,n,F in [('J',4,J),('X2',6,X*X),('Y2',6,Y*Y)]:
        m=match(F,act[op],9); total+=m
        # V^-n times each poly. First prolong the full unconstrained jet,
        # only afterwards evaluate q'', q''', q'''' by the Einstein equations.
        def D(f): return deriv(f)-n*S*f
        fw=[F.derivative(i+6) for i in range(3)]
        fv=[F.derivative(i+3) for i in range(3)]
        energy=dot(v,fv)+2*dot(w,fw)-F-D(dot(v,fw))
        L=[2*x[i]*F.derivative(i)-n*F-D(fv[i])+D(D(fw[i])) for i in range(3)]
        require(D(energy)+dot(v,L)==0,op)
        counts=[match(f.compose(*jet),force[op][key],6) for f,key in
                zip([energy]+[(2*l-sum(L))/4 for l in L],['energy','s1','s2','s3'])]
        print(op,'action',m,'full jet Noether 0, energy and acceleration',counts)
        forces+=sum(counts)
    require(total==2733)
    print('PASS',total,'actions',forces,'reduced terms')
if __name__=='__main__':main()
