from zero import *
import csv
def attach(m,n,w,A):
    with (Path(__file__).resolve().parent/'inputs'/'kerr-qnm-as-extremal-ringdown'/f'path{m}{n}.csv').open() as f:
        row=list(csv.reader(f))[-1]
    orig=ctx.prec
    ctx.prec=128
    l,u=map(int,row[:2])
    assert u==9999000000
    a=(R(l+u)/(2*10**10)).mid()
    v,H,p,q,g=[C(*row[i:i+2]).mid() for i in range(5,15,2)]
    r,t=[R(x).mid() for x in row[15:17]]
    offset=R(u)/10**10-a
    v+=p*offset
    H+=q*offset
    ctx.prec=orig
    j=abs(w-v)/r
    k=abs(A-H-g*(w-v))/t
    print('extremal join',m,n,j.str(4),k.str(4))
    assert j<1 and k<1
def deep(k):
    old=ctx.prec
    ctx.prec=300
    m,X=seed(k)
    for i in range(5):X,_=newton(lambda v:point(m,v,180,33),X,R('1e-18'))
    r=R('1e-34')
    h=R('1e-23')
    L=R('1e-6')
    F=lambda v:point(m,v,210,37)
    v=F(X)
    Mx=[up(y) for y in point(m,[x+box(L) for x in X],60,3)]
    J=[]
    for i in range(3):
        Y=F([x+h*int(j==i) for j,x in enumerate(X)])
        J.append([(y-a)/h+box(q*h/(L*(L-h))) for y,a,q in zip(Y,v,Mx)])
    inv=M(J).transpose().inv()
    for i in range(3):
        assert sum(up(inv[i,j])*(up(v[j])+Mx[j]*r*r/(L*(L-r))) for j in range(3))<r/10
    print('extremal',k,(X[0]+box(r)).str(36),flush=True)
    ctx.prec=old
    return X,r

def dbranch(k):
    m,n=[(2,5),(1,0),(1,1)][k]
    X,r=deep(k)
    H=R('.0002')
    q,_,_=chart(k,X,[R('2e-6')]*3,R(0),H,N=92,L=12)
    assert q[0]<R('.02') and all(x<R('.1') for x in q)
    print('DM small disk',k,'bounds',*[x.str(5) for x in q],flush=True)
    last=X
    err=[R('2e-6')]*3
    count=[1,8,6][k]
    radii=list(map(R,['.00015','.0005','.0006']))
    Y=X
    records=[]
    for j in range(count+1):
        if j==count:
            bc,h=B0,R(0)
            rad=[R('1e-9')]*3
        else:
            bc,h=B0*(2*j+1)/(2*count),B0/(2*count)
            rad=radii
        for i in range(3):
            Y,_=newton(lambda x:fixed(m,bc,x,90,13),Y,R('1e-8'))
        Q,G,F=chart(k,Y,rad,bc,h,N=122 if j==count else 88,L=17 if j==count else 12)
        assert G.norm(2)<lo(G.get(2))/2 and F.norm(2)<lo(F.get(3))/2
        assert all(q<R('0.5') for q in Q),(k,j,Q)
        if j==count:
            assert all(up(x-y)+d<e for x,y,d,e in zip(last,Y,rad,radii))
            attach(m,n,Y[0]+box(rad[0]),Y[1]+box(rad[1]))
            break
        assert all(up(x-y)+e<d for x,y,d,e in zip(last,Y,rad,err))
        last,err=Y,[q*d for q,d in zip(Q,rad)]
        w=Y[0]+box(err[0])
        assert w.real>0
        if k==0:assert -w.imag>R('.707') and w.real<R('.51')
        if k==1:assert R('.038')<-w.imag<R('.039') and w.real>R('.58')
        if k==2:assert R('.118')<-w.imag<R('.120') and w.real>R('.53')
        assert abs(2*Y[2].imag)>2*rad[2]
        records.append([m,n,'DM',j,count,bc,h,*Y,*err])
    print('DM branch',m,n,count,'panels',flush=True)
    return records

def zbranch(job):
    m,j=job
    n=j+int(j>=5) if m==2 else j+2
    radii=list(map(R,['.015','.025','.012'] if m==2 else ['.015','.014','.009']))
    count=34
    h=B0/(2*count)
    p0=-I*(crit(m)[1]-j-R(1)/2)
    records=[]
    for k in range(count+1):
        bc=B0*k/count
        X=center(m,j,bc)
        Q=zchart(m,j,bc,h,X,radii)
        assert all(q<R('.45') for q in Q),(job,k,Q)
        if k:assert all(up(x-y)+e<d for x,y,d,e in zip(last,X,radii,err))
        last,err=X,[q*d for q,d in zip(Q,radii)]
        P=X[0]+box(err[0])
        assert up(X[0]-p0)+err[0]<(R('.14') if m==2 else R('.08'))
        if k:assert up(X[0]-p0)+err[0]<36*(bc-h)
        # Check nonresonance on the entire P disk.
        v=X[0]+box(radii[0])
        b=bc+R(0,h)
        a=(1-b*b).sqrt()
        assert (v.real-m*b/(1+a)-(m-b*v.real)).contains(0)==False,(m,j,k,v)
        assert P.imag>0 and (m-b*P.real)>0
        if m==1:assert (m-b*P.real)/2<R('.51') and b*P.imag/2<R('.026')
        records.append([m,n,'ZDM',k,count,bc,h,*X,*err])
    rad=list(map(R,['.003','.001','.001']))
    assert all(r<d for r,d in zip(rad,radii))
    Q=zchart(m,j,B0,R(0),last,rad)
    assert all(q<R('.45') for q in Q)
    P,A,z=[x+box(q*d) for x,q,d in zip(last,Q,rad)]
    attach(m,n,(m-B0*P)/2,A)
    print('ZDM branch',m,n,'j',j,'max scaled error',max((up(t[7]-p0)+t[10]).upper() for t in records).str(6),flush=True)
    return records
