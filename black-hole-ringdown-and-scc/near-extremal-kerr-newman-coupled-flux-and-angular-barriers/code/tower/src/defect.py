"""Re-expand both adjoint equations without the rolling right-division recurrences."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from pathlib import Path
from flint import ctx,arb,acb,acb_mat
ctx.threads=1
ctx.prec=256
I=acb(0,1)
ns={'history':[]}
src=Path('jost.py').read_text()
assert src.count('        total+=')==1
exec(src.replace('        total+=','        history.append((A,K,B,Z))\n        total+='),ns)
def eye(n):
    E=acb_mat(n,n)
    for i in range(n):E[i,i]=1
    return E
def X(m,h,s):
    L=range(max(m,s),h+1)
    M=acb_mat(len(L),len(L))
    for j,k in enumerate(L):
        M[j,j]=arb(-s*m)/(k*(k+1))
        if j:M[j,j-1]=M[j-1,j]=(arb((k*k-s*s)*(k*k-m*m))/(k*k*(4*k*k-1))).sqrt()
    return M
def block(A,B,C,D):
    return acb_mat(A.nrows()+C.nrows(),A.ncols()+B.ncols(),[
        M[i,j] for left,right in ((A,B),(C,D)) for i in range(left.nrows()) for M in (left,right) for j in range(M.ncols())])
def cat(A,B):
    return acb_mat(A.nrows(),A.ncols()+B.ncols(),[M[i,j] for i in range(A.nrows()) for M in (A,B) for j in range(M.ncols())])
def test(case,h):
    m=case+1
    a=arb('.6')
    b=arb('.0025' if case else '.25')
    w=arb('.5' if case else '.4')
    d=(1-b-a*a).sqrt()
    H=100/w
    c=b+a*a
    X1=X(m,h,1)
    X2=X(m,h,2)
    u,v=X2.nrows(),X1.nrows()
    n=u+v
    L=acb_mat(v,u)
    for j in range(u):L[j+v-u,j]=arb((j+1)*(j+4)).sqrt()
    S=X1*L-L*X2
    ns['history'].clear()
    ns['incoming'](1+d+I*H,a,b,w,m,L,S,X1,X2)
    Hist=ns['history']
    assert len(Hist)==179
    A,B,C,D,G=[],[],[],[],[]
    T=L-a*w*S
    Tt=T.transpose()
    St=S.transpose()
    E,F,O=eye(v),eye(u),acb_mat(u,v)
    Ot=O.transpose()
    Z=acb_mat(n,n)
    vu=block(T,6*E,acb_mat(u,u),-Tt)
    uv=block(Tt,6*F,acb_mat(v,v),-T)
    P,Q=E,F
    # coefficient of z^j in P_resolvent = (iaX)^(j-1), j>=1
    left,right=[],[]
    aux=[]
    for j,(aa,kk,bb,zz) in enumerate(Hist):
        left.append(cat(aa,kk))
        aux.append(cat(bb,zz))
        right.append(aux[j]-(2*aux[j-1] if j else Z)+(c*aux[j-2] if j>=2 else Z))
        G.append([2*I*w,acb(2),2*I*(w*a*a-a*m)-2][j] if j<3 else acb(0))
        if j==0:
            A.append(Z);B.append(uv);C.append(vu);D.append(Z)
        else:
            A.append(3*block(Q,O,Ot,P)-(3*eye(n) if j==1 else Z))
            B.append(block(-3*I*a*St*P,-4*b*(j+1)*(-1)**(j-1)*Q,2*(2*j-1)*P,3*I*a*S*Q))
            C.append(block(-3*I*a*S*Q,4*b*(j-2)*(-1)**(j-1)*P,(2*j-1)*Q,3*I*a*St*P))
            D.append(-3*block(P,Ot,O,Q)-(3*eye(n) if j==1 else Z))
            P=P*(I*a*X1)
            Q=Q*(I*a*X2)
    worst=arb(0)
    for j in range(len(Hist)):
        l=(1-j)*left[j-1] if j else Z
        r=(1-j)*right[j-1] if j else Z
        for k in range(j+1):
            t=j-k
            if t>=2:l=l+left[k]*A[t]+aux[k]*C[t-2]
            r=r+left[k]*B[t]+right[k]*D[t]
            if t<3:r=r+G[t]*aux[k]
        vals=l.entries()+r.entries()
        assert all(z.contains(0) for z in vals),(case,h,j)
        worst=max(worst,(max(abs(z).upper() for z in vals)/H**j).upper())
    assert worst<arb('1e-54')
    print('case',case,'ell',h,'179 paired coefficient tests PASS, scaled maximum',worst.str(8),flush=True)
for k,h in [(0,3),(1,3),(0,8),(1,10)]:test(k,h)
