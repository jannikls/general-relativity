from rat import *
weights=[(1,1),(1,-1),(-1,1),(-1,-1),(0,0),(0,0)]
def geometry(r,t,l,n,X,T):
 # l=tau', n=rho', T=1/R. J follows from eth tau' and conjugate P rho.
 Z=asF(0)
 J=t*l+r*n*(1-T)+X*(1-T**2)/2
 C=r*n*T+t*l*T-X+J
 A=[r,t,l,n]
 background=[[r*r,t*r*(1+T),2*r*l,C],
             [r*t*(1-T),t*t,J,2*n*t],
             [2*r*l,J,l*l,n*l*(1-T)],
             [C,2*n*t,n*l*(1+T),n*n]]
 for i in I:
    background[i].extend([3*X*A[i],-T*A[i]*(1+[-1,1,1,-1][i]*T)])
 # reconstruct commutators from vacuum spin curvatures, using the off-diagonal connection.
 O=[[Z,l],[Z,n],[r,Z],[t,Z]]
 B=[[Z,-t*T],[r*T,Z],[Z,n*T],[-l*T,Z]]
 def entry(i,j,u):
    if j^u==2:return O[i][j//2]
    if j^u==1:return B[i][j%2]
    return Z
 def diag(G,i,j):return G[i][0]*G[j][1]-G[i][1]*G[j][0]
 def bracket(i,j,f,vector,p=0,q=0):
    P=-int(i//2+j//2==1)*(j%2-i%2)*X-diag(O,i,j)
    Q=-int(i%2+j%2==1)*(j//2-i//2)*X*T**3-diag(B,i,j)
    return sum((entry(j,i,d)-entry(i,j,d))*vector[d] for d in I)+(p*P+q*Q)*f
 return background,bracket
def checkcoords():
 s,c,y,M=setup('s c y M')
 z=s+c;Z=s-c
 sig=z*Z;a2=-2*y*y-c*c
 delta=s*s-2*s*M+a2
 r=-1/Z;t=-y/sig;l=-y/Z**2;n=delta/(2*sig*Z);X=-M/Z**3;T=Z/z
 A=[r,t,l,n,X,T]
 data,br=geometry(*A)
 gauge=[0,c/(4*y*z),-l-c/(4*y*Z),-n+(s-M)/(2*sig)]
 bar=[0,t*T-c/(4*y*z),c/(4*y*Z),-n*T+(s-M)/(2*sig)]
 # scaled angular derivative dtheta/sqrt(2). Last entry uses phi/a.
 V=[[1,0,(s*s+a2)/delta,1/delta],[0,1/z,y/z,-1/(2*y*z)],[0,1/Z,-y/Z,1/(2*y*Z)],[-delta/(2*sig),0,(s*s+a2)/(2*sig),1/(2*sig)]]
 def diff(i,f,p,q):
    return asF(f).diff([V[i][0],-y*V[i][1],c*V[i][1]/2])-(p*gauge[i]+q*bar[i])*f
 for h,(p,q) in enumerate(weights):
    for i in I:
        d=diff(i,A[h],p,q)-data[i][h]
        assert not d,(i,h,d)
 for i,j in pairs:
    for v in zip(*V):
        d=diff(i,v[j],*weights[j])-diff(j,v[i],*weights[i])-br(i,j,0,v)
        assert not d,(i,j,d)
    for p,q in [(1,0),(0,1)]:
        def second(i,j):return diff(i,diff(j,asF(1),p,q),p+weights[j][0],q+weights[j][1])
        d=second(i,j)-second(j,i)-br(i,j,1,[diff(k,asF(1),p,q) for k in I],p,q)
        assert not d,(i,j,p,q,d)
 print('Kinnersley tetrad: all 24 first derivatives, 24 principal and 12 weight coefficients verified')
def one():
 G=setup('r t l n X T a u v A B pu eu ev')
 r,t,l,n,X,T,a,u,v,A,B,pu,eu,ev=G
 op,br=geometry(*G[:6])
 for h,(p,q) in enumerate(weights):
    w=[o[h] for o in op]
    for i,j in pairs:assert not w[j].diff(op[i])-w[i].diff(op[j])-br(i,j,G[h],w,p,q)
 print('36 independent background identities')
 O=asF(0)
 df=[u,v,O,O]
 da=[r*a+A,t*a+B,u-l*a,v-n*a]
 du=[pu,eu]+[br(j,0,O,df) for j in (2,3)]
 dv=[eu+br(0,1,O,df),ev]+[br(j,1,O,df) for j in (2,3)]
 assert not du[3]-l*(1+T)*v and not dv[2]-n*(1-T)*u
 for i in I:op[i].extend([da[i],du[i],dv[i]]+[O]*5)
 for j in (2,3):
    for i,w,x,p,q,remove in [(0,da,a,2,0,r*a),(1,da,a,2,0,t*a),(0,du,u,1,1,O),(1,du,u,1,1,O),(1,dv,v,1,-1,O)]:
        op[j].append(w[j].diff(op[i])+br(j,i,x,w,p,q)-remove.diff(op[j][:9]))
    del op[j][9:14]
 L=v*A-u*B-3*X*a*a/2
 F1,F2=[L.diff(op[i]) for i in (2,3)]
 P=(F1.diff(op[2])-2*l*F1)/u
 Q=(F2.diff(op[3])-2*n*F2)/v
 J=F1.diff(op[3])-n*F1-l*(1+T)*F2
 print('independent one-sided equations',P,Q,J)
 for w in [P,Q]:assert not w-sum(x*w.part(i) for i,x in enumerate(G[6:9],6))
 det=P.part(7)*Q.part(8)-P.part(8)*Q.part(7)
 u1=a*(P.part(8)*Q.part(6)-P.part(6)*Q.part(8))
 v1=a*(Q.part(7)*P.part(6)-Q.part(6)*P.part(7))
 test=J.sub(G[:6]+[a*det,u1,v1]+G[9:])
 at=G[:5]+[asF(1)]+G[6:]
 d0=det.sub(at)
 assert not d0+(2*r*n+2*t*l-X)**2-16*r*n*t*l
 assert not test.sub(at)
 assert not test.part(5).sub(at)-72*X**2*a**2*n*l*(r*n-t*l)*d0
 print('Cramer tests passed at T=1, derivative d/dT',test.part(5).sub(at))
 # equator with s=1/b, y=i aK/sqrt2
 b,y,M=setup('b y M')
 d=b**-2-2*M/b-2*y*y
 R=-b; N=d*b**3/2; t=-y*b*b; X=-M*b**3
 w=-(2*R*N+2*t*t-X)**2+16*R*N*t*t
 print('equatorial determinant',w,'rrP-ttP',R*N-t*t)
 assert not ((w/b**4+1).sub([asF(0),y,M]))
if __name__=='__main__':checkcoords();one()
