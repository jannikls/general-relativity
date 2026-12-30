"""Majorize pointwise in the spectral disk before any radial recurrence.
A translated quadratic and a max-row tail keep this distinct from the original growth checks."""
from validation import R,C,Mat,ctx,prep,order
from radial import pieces
rings={
'mono':('2.810552548827147555808200835860600700151836568628105','0','.001','1e-18',6,'4.73e-33'),
'dip':('-2.2469130388','1.6358236680','.12','.0001',12,'5e-6'),
'odd':('-1.82724','6.189826','.24','.0003',20,'7e-8'),
'quad':('-.3846','3.6158','2','.03',66,'25')}
def growth(data,mode,m=170):
    x,y,U,u,n,g=rings[mode]
    c=C(x,y); U=R(U);cap=abs(c)+U
    order(m)
    d=dict(mono=3,odd=2,dip=5,quad=5)[mode]
    I=Mat([[int(j==k) for k in range(d)] for j in range(d)])
    def direct(a,b,e):
        return abs(a+c*(b+c*e))+U*(abs(b+2*c*e)+U*abs(e))
    def dual(t):
        return Mat([[sum(t[k,k] for k in range(d) if k!=j) if j==h else t[h,j] for h in range(d)] for j in range(d)])
    def maximum(t):
        return max(a.upper() for a in t.entries())
    for i,kind,z in pieces(data,mode):
        def stamp(f):return Mat([[f(*item) for item in row] for row in z])
        A=[stamp(lambda a,b,e:direct(a.p[k],b.p[k],e.p[k])) for k in range(m+1)]
        T=stamp(lambda a,b,e:a.e+cap*b.e+cap*cap*e.e)
        flip=(mode in ['mono','dip'] and i>=12) or (mode=='quad' and i>=24)
        if kind=='center':
            if mode=='mono':v=[1,3,2*cap]
            elif mode=='odd':v=[1,R(3)/4]
            elif mode=='dip':v=[0,0,2*cap/3,2*cap,1]
            else:
                h=2*max(A[0][4,0].upper(),A[0][4,4].upper())
                v=[1,2,h/4,h,1]
            v=Mat([[x] for x in v])
        if kind in ['sound','light']:
            k=3 if mode=='quad' and i==27 else 1
            base,beta,e=[sum(z[j][j][p].p[0] for j in range(d)) for p in range(3)]
            assert e.contains(0)
            if flip:v=Mat([[A[0][k,h]] for h in range(d)])
            elif mode=='odd':v=Mat([[1],[0]])
            else:
                v=Mat([[1]]*5)
                if i==12:rr=max(A[0][1,j].upper() for j in range(d))
        if flip:
            T=dual(T)
            A=list(map(dual,A))
        rate=max(sum(row).upper() for row in sum(A,T).tolist())
        assert rate<m+1,(mode,i,rate)
        Y=[v];total=v
        for j in range(1,m+1):
            t=A[j]*v
            for k in range(1,j):t+=A[j-k]*Y[k]
            if kind=='center':
                W=A[0]+j*I
                if mode=='mono':
                    dist=abs(j-R(1)/2+c)-U
                    assert dist>0
                    def minor(a,b):
                        l,h=[k for k in range(d) if k!=b]
                        p,q=[k for k in range(d) if k!=a]
                        return (W[l,p]*W[h,q]+W[l,q]*W[h,p])*2/(j*(2*j+3)*dist)
                    t=Mat([[minor(a,b) for b in range(3)] for a in range(3)])*t
                else:
                    ell=1 if mode=='dip' else 2
                    den=R(j)*(2*j+2*ell+1)/2
                    v0=[]
                    for k in range(0,d-1,2):
                        v0.extend([(W[k+1,k+1]*t[k,0]+W[k,k+1]*t[k+1,0])/den,
                                   (W[k+1,k]*t[k,0]+W[k,k]*t[k+1,0])/den])
                    if d==5:
                        dist=abs(j+R(ell-1)/2+c)-U
                        assert dist>0
                        v0.append((t[4,0]+sum(W[4,k]*v0[k] for k in range(4)))/dist)
                    t=Mat([[a] for a in v0])
            elif kind in ['sound','light']:
                dist=abs(j-base-beta*c)-abs(beta)*U
                assert dist>0
                t=(t+A[0]*t/dist)/j
            else:t=t/j
            Y.append(t);total+=t
        extra=maximum(total)*rate/(m+1-rate)
        v=Mat([[(p+extra).upper()] for p in total.entries()])
        if i==11:end=v
        if i==16 and mode=='quad':left=maximum(v)
        if i==23:
            end2=v
            if mode=='quad':right=maximum(v)
    if mode=='quad':bound=5040*maximum(end)**2*left**3*rr*5*right*maximum(v)
    elif mode=='odd':bound=end2[0,0]*v[1,0]+end2[1,0]*v[0,0]
    else:bound=(end.transpose()*v)[0,0]
    loss=2*bound*(R(u)/U)**n/(1-R(u)/U)
    print('outer validation',mode,ctx.prec,bound.str(10),'loss',loss.str(10))
    assert loss<R(g)/1000
if __name__=='__main__':
    data,_=prep()
    for bits in (256,512):
        ctx.prec=bits
        for mode in rings:growth(data,mode)
        print('PASS envelopes',bits)
