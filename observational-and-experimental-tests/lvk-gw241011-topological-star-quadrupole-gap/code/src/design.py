"""Reconstruct all designs independently. Preserve binary operation order for SHA comparison.
Eliminate nuisance columns one at a time exactly, compare QR and inverse triangular solves.
"""
import numpy as np, lal as l, lalsimulation as ls, csv,hashlib,math
from fractions import Fraction as R
from pathlib import Path
from numpy import pi, log, sqrt
from scipy.linalg import solve_triangular,qr
def require(x,*why):
    if not x:raise ValueError(why)
def read(k):return list(csv.DictReader(open('evidence/'+k+'.tsv'),delimiter='\t'))
mat={r['case']:r for r in read('rational_fisher')}
def schur(A,key):
    r=mat[key]
    dig=hashlib.sha256(A.astype('<f8').tobytes()).hexdigest()
    print(key,'design',dig,flush=True)
    require(dig==r['design_sha256'],key)
    # A single 2^-160 lattice covers nonzero entries in these designs.
    B=[[int(float(t)*2**160) for t in col] for col in A.T]
    require(all(float(t)==k/2**160 for col,C in zip(A.T,B) for t,k in zip(col,C)),key)
    G=[[R(sum(map(int.__mul__,c,d)),2**320) for c in B] for d in B]
    while len(G)>2:
        pivot=G[0][0];require(pivot>0)
        G=[[a-b[0]*h/pivot for a,h in zip(b[1:],G[0][1:])] for b in G[1:]]
    (a,b),(d,c)=G
    require(b==d and a>0 and a*c>b*b)
    require((a,b,c)==tuple(R(r[k]) for k in ('J11','J12','J22')),key)
    print('EXACT',key,*map(float,(a,b,c)), 'b/a',float(b/a))
    return np.array(G,float)
def psds():
    for detector,fn in [('ET',ls.SimNoisePSDEinsteinTelescopeP1600143),('CE',ls.SimNoisePSDCosmicExplorerP1600143)]:
        a=l.CreateREAL8FrequencySeries('psd',l.LIGOTimeGPS(0),0,.01,l.DimensionlessUnit,100001)
        ret=fn(a,1);require(ret==0)
        g=a.data.data.copy()
        digest=hashlib.sha256(g.astype('<f8').tobytes()).hexdigest()
        require(digest in Path('evidence/fisher.log').read_text())
        print(detector,digest)
        yield detector,g
curves=dict(psds())
def weight(det,f):
    if det in curves:return np.interp(f,.01*np.arange(100001),curves[det])
    arm=2.5e9; angle=2*pi*f*arm/l.C_SI
    p=(1.5e-11)**2*(1+(.002/f)**4)
    t=(3e-15)**2*(1+(.0004/f)**2)*(1+(f/.008)**4)
    response=10/(3*arm**2)*(p+2*(1+np.cos(angle)**2)*t/(2*pi*f)**4)*(1+.6*angle*angle)
    return response+9e-45*f**(-7/3)*np.exp(-f**.138-221*f*np.sin(521*f))*(1+np.tanh(1680*(.00113-f)))
def wave(f,param,alt=False):
    m,n,u,w=param;X=m/(m+n);Y=1-X;eta=X*Y
    v=(pi*l.MTSUN_SI*(m+n)*f)**(1/3);z=log(v)
    options=l.CreateDict()
    ls.SimInspiralWaveformParamsInsertdQuadMon1(options,float(alt))
    ls.SimInspiralWaveformParamsInsertdQuadMon2(options,float(alt))
    c=ls.SimInspiralTaylorF2AlignedPhasing(m*l.MSUN_SI,n*l.MSUN_SI,u,w,options)
    F=0.
    for j in range(8):
        F+=(c.v[j]+c.vlogv[j]*z+c.vlogvsq[j]*z*z)*v**(j-5)
    A=X**3*u*(1+3*u*u)+Y**3*w*(1+3*w*w)
    B=4*pi*A+X**4*(1+3*u*u)*(1+sqrt(1-u*u))+Y**4*(1+3*w*w)*(1+sqrt(1-w*w))
    S=(u*X*(73*X+45*Y)+w*Y*(73*Y+45*X))/3
    T=3/(128*eta)*(-10*A*z/3-5*v**2*A*(952*eta+995)/168+5*v**3*z*(-4*B+A*S)/3)
    return F+T,T,-75/(64*eta*v)*((X*u)**2+(Y*w)**2),c.v[4]
def compare(row):
    det=row['det'];kind=row['variant'];u=float(row['chi1']);w=u/2
    m,n,dist,lower={'LISA':(800000.,400000.,10000.,1.e-5),'ET':(20.,10.,500.,3.),'CE':(20.,10.,500.,5.)}[det]
    N=8192 if kind=='mesh' else 16384; h=.00015 if kind=='step' else .0003
    M=(m+n)*l.MTSUN_SI;mc=M*(m*n/(m+n)**2)**.6
    lo=max(lower,(5/(256*126230400))**(3/8)*mc**(-5/8)/pi)
    hi=(.32 if kind=='short' else 1/sqrt(6))**3/(pi*M)
    f=np.geomspace(lo,hi,N+1);delta=f*log(hi/lo)/N;delta[0]*=.5;delta[-1]*=.5
    scale=sqrt(5/24)*pi**(-2/3)*mc**(5/6)*f**(-7/6)/(dist*1e6*l.PC_SI/l.C_SI)
    weights=2*scale*sqrt(delta/weight(det,f))
    rho=sqrt(weights@weights)
    pts=[m,n,u,w];F,T,Q,p=wave(f,pts);G,_,_,q=wave(f,pts,True)
    require(np.max(np.abs(Q*(pi*M*f)**(1/3)-(q-p)))<1e-12)
    C=[f**0,2*pi*f]
    for j in range({'fixedintrinsic':0,'fixedspin':2}.get(kind,4)):
        terms=[]
        for i in [-2,-1,1,2]:
            shifted=pts.copy()
            shifted[j]=pts[j]*np.exp(i*h) if j<2 else pts[j]+i*h
            terms.append(wave(f,shifted)[0])
        a,b,c,d=terms
        C.append((a-8*b+8*c-d)/(12*h))
    if u:C.append(G-F if kind=='plus3PN' else Q)
    C.append(T)
    A=(np.array(C)*weights).T
    # QR on unnormalized original columns instead of normal-equation inversion.
    r=qr(A,mode='economic')[1]
    k=2 if u else 1
    V=solve_triangular(r[-k:,-k:],np.eye(k));cov=V@V.T
    J=r[-k:,-k:].T@r[-k:,-k:]
    if u==.2 and kind=='base':
        exact=schur(A,det+'_base')
        require(np.allclose(J,exact,rtol=1e-8,atol=0))
    cond=np.linalg.cond(A/np.linalg.norm(A,axis=0))
    sh=sqrt(cov[-1,-1]);sd=sqrt(cov[0,0]) if u else np.inf
    vals=[w,N,h,dist,lo,hi,rho,cond,sd,sh]
    if u:
        d0=min(-1,J[0,1]/J[0,0]);Z=lambda d:np.linalg.norm(r[-2:,-2:]@[d,-1])
        edge=1 if 3*sd<=1 else 1/(2*np.cosh(np.arccosh(6*sd-1)/3)-1)
        vals.extend([cov[1,0]/sd/sh,1/sd,1/sh,Z(-1),d0,edge,3*sh*rho,3*sd*rho,Z(d0),3*rho/Z(d0),Z(-5)])
    else:vals.extend([np.nan,0,1/sh,1/sh,np.nan,0,3*sh*rho,np.inf,np.nan,np.nan,np.nan])
    keys=[key for key in row if key not in ('det','chi1','variant')]
    require(len(keys)==len(vals))
    for k,t in zip(keys,vals):
        v=float(row[k])
        require((np.isnan(v) and np.isnan(t)) or math.isclose(t,v,rel_tol=2e-8,abs_tol=1.e-14),det,kind,k,t,v)
    print('QR',det,kind,u,rho,sd,sh,vals[-3])
rows=read('fisher')
require(len(set((r['det'],r['variant'],r['chi1']) for r in rows))==len(rows)==51)
for row in rows:compare(row)
print('PASS all 51 rows, 3 exact Schur complements')
