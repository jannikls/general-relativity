"""Rational coordinates for the three boundary problems. No numeric fitting."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import sympy as s
import json
from itertools import combinations
base=Path(__file__).resolve().parents[1]/'data'
r=s.Rational; eye=s.eye(8); zero=s.zeros(8)
perm=[3,4,5,0,1,2,7,6]; L=eye[perm,:]; eta=s.diag(-1,1,1,-1,1,1,-1,-1)
d=[1,130,390,13,10,30,3,39]
e=[r(3,50),6,r(87,2000),r(39,50),78,r(1131,2000),r(1131,2000),r(87,2000)]
H=s.zeros(8)
for i,row,den in [(0,[10,0,-1,0,-2,-2,10,-2],10),(1,[-2,0,0,0,1,0,0,0],1),
                  (2,[100,-1,-10,-5,-20,-21,100,-20],100),(7,[50,-2,-5,-10,-10,-13,55,-10],100)]:
    H[i,:]=s.Matrix([row])/den
    for j,k in enumerate(perm):H[perm[i],j]=eta[i,i]*eta[k,k]*H[i,k]*s.sqrt(r(13*d[k],d[j]))
assert H*s.diag(*d)*eta*H.T==s.diag(*e)*eta
G=s.diag(*[1/s.sqrt(a) for a in e])*H*s.diag(*map(s.sqrt,d))
assert G*L*G.T==L and G*eta*G.T==eta
def unit(i,j):return eye[:,i]*eye[j,:]
Q0=s.diag(0,0,2,0,0,-2,2,-2)-4*(unit(2,7)+unit(5,6)-unit(7,2)-unit(6,5))
D0=-Q0+s.diag(0,0,-6,0,0,6,-6,6)
Hi=H.inv()
def rot(A):return Hi*A*H
Q=rot(Q0); D=rot(D0)
E=s.diag(-2,0,0,2,0,0,-2,2)
B=-r(2,3)*unit(3,6)-r(2,13)*unit(6,3)+r(2,39)*unit(0,7)+2*unit(7,0)
def adj(A):return s.diag(*d)*eta*A.T*eta*s.diag(*[r(1,a) for a in d])
def sym(A):return (A+adj(A))/2
def U(A):
    A=sym(A)
    return (-A[6,6]-A[0,0])/4
def W(A):return -r(3,2)*sym(A)[3,6]
assert U(Q)==-25 and U(D)==-80 and W(Q)==0 and W(D)==-390
assert U(E)==1 and W(B)==1 and adj(B)==B
assert (E*E).trace()==16 and (B*B).trace()==r(16,39)
z=r(16,5)
def read(m):
    R=json.loads((base/('coef%d.json'%m)).read_text())
    def unpack(lst):
        A=s.zeros(8)
        for i,j,t in lst:A[i,j]=r(t)
        return A
    return {k:list(map(unpack,v)) for k,v in R.items()}
def normalize(rows):
    # A single channel multiplier makes the complete column rational.
    i,j=next((i,j) for i in range(8) for j in range(8) if rows[0][i,j] or rows[1][i,j])
    a=s.sqrt(r(e[j],e[i]))
    def rational(A):
        out=s.zeros(8)
        for i,j in A.todok():out[i,j]=A[i,j]*a*s.sqrt(r(e[i],e[j]))
        assert all(t.is_Rational for t in out)
        return rot(out)
    return a,rational
def vec(A):return sym(A).reshape(64,1)
def block(A):return s.Matrix.hstack(*A)
def stack(*A):return s.Matrix.vstack(*A)
def piv(A):return list(A.rref()[1])
def dump(A):return [[str(t) for t in row] for row in A.tolist()]
systems={}
def solve(key,A,Y,readout=None):
    ii=piv(A.T); jj=piv(A); R=A.extract(ii,jj)
    sol=R.inv()*Y[ii,:]
    X=s.eye(A.cols)[:,jj]*sol
    assert A*X==Y
    free=[j for j in range(A.cols) if j not in jj]
    if free:
        Z=s.eye(A.cols)[:,free]-s.eye(A.cols)[:,jj]*R.inv()*A.extract(ii,free)
        assert A*Z==s.zeros(A.rows,len(free)) and readout*Z==s.zeros(readout.rows,len(free))
    print(key,A.shape,'rank',len(ii),'redundant',A.rows-len(ii),'free',free,'all residuals and readout ambiguities ZERO')
    systems[key]=dict(A=dump(A),rhs=dump(Y),rows=ii,cols=jj,output=dump(readout),result=dump(readout*X))
    return X
def physical(F):
    T=s.diag(1,1/s.sqrt(39),1/s.sqrt(39))[:F.rows,:F.rows]
    return (T*F*T.inv()).applyfunc(s.simplify)
def output(A):return s.Matrix([U(A),W(A)])
def modes(m):
    C=read(m); cols=[]; responses=[]; scales=[]; bases=[]
    for name,row in C.items():
        a,f=normalize(row);scales.append(str(a*a))
        T=list(map(f,row)); bases.append(T[0])
        col=vec(T[0]); res=output(T[-1])
        if m==1:
            col=stack(col,vec(T[1]))
            shifts=-block([output(Q),output(D)]).inv()*output(T[-2])
            res+=block([3*output(D),12*output(Q)])*shifts
        cols.append(col);responses.append(res)
    Y=block([vec(E),vec(B)])
    if m==1:
        Y=stack(Y,s.zeros(64,2));cols.extend([stack(s.zeros(64,1),vec(A)) for A in [E,-B]])
        responses.extend([s.zeros(2,1)]*2)
    A=block(cols); R=block(responses)
    X=solve(str(m),A,Y,R)
    F=physical(R*X)
    print('K',F,'k',s.N(F/(2*25**5),14))
    systems[str(m)].update(scales=scales,solution=dump(X),H=dump(H),e=list(map(str,e)),d=d)
    if m==2:
        for i,(T,y) in enumerate(zip(bases,responses)):
            assert y==[-96,24,-16][int(i>=2)+int(i>=10)]*output(T)
        print('projectors',[(block([output(t) for t in bases[a:b]])*X[a:b,:]).tolist() for a,b in [(0,2),(2,10),(10,16)]])
        assert F==s.Matrix([[-87616,-16000*s.sqrt(39)],[-16000*s.sqrt(39),-87616]])
    else:
        print('CM rows',X[-2:,:])
        assert F==s.Matrix([[r(-13488,25),-r(76736,25)*s.sqrt(39)],[-r(76736,25)*s.sqrt(39),r(-13488,25)]])
    return bases
def axis(bases,wey):
    C=read(0); kB,kS,sB,sS,aB,aS=map(rot,C.pop('bg'))
    assert kS==2*Q
    cm=lambda A,X:A*X-X*A
    Hgens=[cm(a,b) for a,b in combinations(bases,2)]
    hx=[Hgens[i] for i in piv(block([A.reshape(64,1) for A in Hgens]))]
    assert len(hx)==12
    inds=[(3,6),(4,6),(5,6),(1,6),(2,6),(3,5),(3,4),(5,0),(4,0)]
    take=piv(block([vec(A) for A in bases]).T); assert len(take)==16
    v=lambda A:vec(A)[take,:]
    def col(t2=zero,t1=zero,t0=zero,kb=zero,ks=zero,nb=0,ns=0):
        c0=t0-r(4,3)*t2+wey*r(2,3)*(sym(t2)*Q).trace()/16*Q
        return stack(v(t2),v(t1),v(c0),s.Matrix([ks[ij] for ij in inds]+[kb[ij] for ij in inds[:5]]+[nb,ns]))
    cols=[]; obs=[]
    def record(y,q=zero,dip=zero,da=0):
        cols.append(y)
        dm,dm1,dn,dj=-U(q),-U(dip),W(q),W(dip)
        obs.append(s.Matrix([-(100*da+4*dm-2*z*dm1+z*z*dm),
                            (4+z*z)*dn-2*z*dj+2*W(D)/25*(-dm1+z*dm),
                            dj-z*dn]))
    for row in C.values():
        a,f=normalize(row)
        record(col(*map(f,row[:5]),*(a*t[0,0] for t in row[5:])))
    for A in bases:record(col(zero,zero,2*A,cm(kB,A),cm(kS,A)))
    for A in hx:record(col(zero,zero,zero,cm(kB,A),cm(kS,A)),cm(Q,A),cm(D,A))
    record(col(kb=sB,ks=sS,nb=3),Q,D);record(col(kb=aB,ks=aS,nb=-r(3,2)),zero,D/2,1)
    record(col(t1=-E,t0=z*E))
    Y=block([stack(v(V),-2*z*v(V),z*z*v(V),s.zeros(16,1)) for V in [E,B]]+[col(t1=B,t0=-z*B)])
    R=block(obs);X=solve('0_'+str(wey),block(cols),Y,R)
    F=physical(R*X)
    print('wey',wey,'gamma',X[-1,:],'K',F,'k',s.N(F/(2*25**5),12),'skew',F-F.T)
    if wey==1:
        assert F==F.T and F[0,0]==r(45457776,4075) and F[1,1]==r(-183205152,815) and F[0,1]==-r(52796672,4075)*s.sqrt(39)
        assert X[-1,1]==-r(4,5)
    else:assert F!=F.T
if __name__=="__main__":
    print('scaled Q,D',Q,D)
    b=modes(2);modes(1)
    for w in [1,0,-1]:axis(b,w)
    (base/'systems.json').write_text(json.dumps(systems,separators=(',',':'))+'\n')
