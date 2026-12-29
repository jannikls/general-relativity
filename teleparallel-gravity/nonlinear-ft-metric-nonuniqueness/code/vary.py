"""Direct action variation and coordinate Ricci tensor. No symmetry reduction.
Here e has internal rows and coordinate columns, de[mu] is the full derivative.
"""
from itertools import combinations
from flint import arb_mat as Mat
from signed_chart import A, S, action, nearzero, require

D=range(4)
eta=(-1,1,1,1)
metric=Mat([[eta[i]*int(i==j) for j in D] for i in D])
basis={(i,j): Mat([[int((a,b)==(i,j)) for b in D] for a in D]) for i in D for j in D}
O=Mat(4,4)

def size(m): return max(x.abs_upper() for x in m.entries())

def framejet(radial):
    # Keep Cartesian internal axes. Both angular variables are differentiated.
    def line(v):
        a,b,c,d,r=radial(v[0],v[1])
        theta=S([A(9)/8,v[2]])
        az=S([A(5)/7,v[3]])
        st,ct=theta.sin_cos()
        sf,cf=az.sin_cos()
        n=[st*cf,st*sf,ct]
        nt=[ct*cf,ct*sf,-st]
        nf=[-st*sf,st*cf,S([0])]
        rows=[[a,b,S([0]),S([0])]]+[[n[i]*c,n[i]*d,r*nt[i],r*nf[i]] for i in range(3)]
        return [Mat([[x[q] for x in row] for row in rows]) for q in range(3)]
    pure=[line([int(i==j) for i in D]) for j in D]
    e=pure[0][0]
    de=[p[1] for p in pure]
    dd=[[O]*4 for _ in D]
    for i in D:
        require(size(pure[i][0]-e)<A("1e-80"),'different centres')
        dd[i][i]=pure[i][2]*2
    for i,j in combinations(D,2):
        second=line([int(k in (i,j)) for k in D])[2]
        dd[i][j]=dd[j][i]=second-pure[i][2]-pure[j][2]
    return e,de,dd

def inversejet(jet):
    e,de,dd=jet
    u=e.inv()
    du=[-u*m*u for m in de]
    ddu=[[-u*(dd[i][j]*u+de[i]*du[j]+de[j]*du[i]) for j in D] for i in D]
    for a in D:
        for i in D:
            nearzero((e*u)[a,i]-int(a==i))
            nearzero((u*e)[a,i]-int(a==i))
    return u,du,ddu

def forms(de):
    return [Mat([[de[i][a,j]-de[j][a,i] for j in D] for i in D]) for a in D]

def density_line(name,u,det,dE,F,dF):
    # Coefficients through order 2 of det(e+h*dE) f(T(e+h*dE,F+h*dF)).
    # F is the exterior derivative of e, independent in the Lagrangian.
    k=u*dE
    k2=k*k
    tr=sum(k[i,i] for i in D)
    vol=det*S([1,tr,(tr**2-sum(k2[i,i] for i in D))/2],prec=3)
    v=-k*u
    w=k2*u
    s={}
    for a in D:
        r0=F[a]*u
        r1=F[a]*v+dF[a]*u
        r2=F[a]*w+dF[a]*v
        f0=u.transpose()*r0
        f1=u.transpose()*r1+v.transpose()*r0
        f2=u.transpose()*r2+v.transpose()*r1+w.transpose()*r0
        for b in D:
            for c in D:
                s[a,b,c]=S([f0[b,c],f1[b,c],f2[b,c]],prec=3)
    T=S([0],prec=3)
    for c in D:
        trace=sum(s[a,a,c] for a in D)
        T-=eta[c]*trace*trace
        for a in D:
            for b in D:
                # second summand S^a_bc S^c_ba eta^bb / 2
                t=s[a,b,c]
                T+=eta[b]*t*(eta[a]*eta[c]*t+2*s[c,b,a])/4
    return vol*action(name,T),T

def euler(name,jet):
    e,de,dd=jet
    u=e.inv()
    det=e.det()
    F=forms(de)
    zero=[O]*4
    def density(a,b): return density_line(name,u,det,a,F,b)
    # First vary each of 16 components at fixed gradient.
    partial=Mat([[density(basis[a,j],zero)[0][1] for j in D] for a in D])
    divergence=Mat(4,4)
    T=density(O,zero)[1][0]
    dT=[]
    for i in D:
        dF=forms(dd[i])
        dT.append(density(de[i],dF)[1][1])
        # Mixed Hessian D^2 L[(e_i, de_i), (0, unit_i^aj)] by polarization.
        for a in D:
            for j in D:
                if i==j: continue  # identically zero by antisymmetry of de
                unit=basis[i,j]-basis[j,i]
                plus=dF.copy()
                minus=dF.copy()
                plus[a]=dF[a]+unit
                minus[a]=dF[a]-unit
                val=(density(de[i],plus)[0][2]-density(de[i],minus)[0][2])/2
                divergence[a,j]+=val
    return partial-divergence,partial,T,dT

def ricci(jet):
    e,de,dd=jet
    def q(a,b): return a.transpose()*metric*b
    g=q(e,e)
    dg=[q(t,e)+q(e,t) for t in de]
    ddg=[[q(dd[i][j],e)+q(e,dd[i][j])+q(de[i],de[j])+q(de[j],de[i])
          for j in D] for i in D]
    h=g.inv()
    dh=[-h*t*h for t in dg]
    def lc(t,i,j,k):
        return (t[i][j,k]+t[j][i,k]-t[k][i,j])/2
    def gamma(hh,dt,a,b,c): return sum(hh[a,k]*lc(dt,b,c,k) for k in D)
    G={(a,b,c):gamma(h,dg,a,b,c) for a in D for b in D for c in D}
    def diff(t,a,b,c): return gamma(dh[t],dg,a,b,c)+gamma(h,ddg[t],a,b,c)
    R=Mat(4,4)
    for i in D:
        for j in D:
            R[i,j]=sum(diff(k,k,i,j)-diff(j,k,i,k)+sum(
                G[k,k,l]*G[l,i,j]-G[k,j,l]*G[l,i,k] for l in D) for k in D)
    for x in (R-R.transpose()).entries(): nearzero(x)
    hh=h*R*h*R
    return sum(hh[i,i] for i in D),R,g,h

def past(R,static):
    def radial(a,b):
        r=S([R,b])
        j=-(2/r).sqrt()
        D0=1-2/r
        return S([1]),j/D0 if static else S([0]),j,1/D0 if static else S([1]),r
    return framejet(radial)
