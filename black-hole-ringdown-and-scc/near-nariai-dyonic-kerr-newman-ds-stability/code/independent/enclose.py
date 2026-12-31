"""Validate joint shooting roots in complex polydisks by a Cauchy bound.

See Supplement.md B.3. qnm.json supplies initial guesses and the table
frequencies. Only the exact dyadic midpoint after polish enters the proof.
All accept/reject decisions use interval inequalities. Floats are for display.
"""
from pathlib import Path
import json
from qnm import acb, arb, ctx, Poly, X, geom, block, models, residual
ctx.prec=896
ctx.threads=1
N=395
R=arb('1e-20')
h=arb('1e-78')
r=arb('1e-55')
rho=arb('.54')
def need(b,reason):
    if not b:
        raise ArithmeticError(reason)

def disk(rad):
    return acb(arb(0,rad.upper()),arb(0,rad.upper()))

def validate_geometry(g):
    M,Q,a,H,rp,rc=g
    D=(X*X+a*a)*(1-H*X*X)-2*M*X+Q*Q
    for i,sgn in ((rp,1),(rc,-1)):
        need(sgn*D.derivative()(i).real>0,'horizon derivative')
        need(D(i).contains(0),'horizon')
        if rp!=1:
            need(sgn*D(i.lower()).real<0 and sgn*D(i.upper()).real>0,'horizon root not bracketed')
    need(Q>0 and H>0 and rp>0 and rc>rp and a>0,'geometry')
    # The other roots lie on opposite sides of zero, both below the event root.
    need(D(0).real>0,'constant coefficient')
    q=Q*Q
    b=M*M-q*(1-H*a*a)
    E=2*q*a*a/((b*b+4*H*a*a*q*q).sqrt()+b)
    need(E>0 and E<rp*rp,'spin denominator')

def advance(eq,start,step,power,first,state,scale):
    x=Poly([start,step])
    D,A,B,C,F=(p(x) for p in eq)
    a,b,c,f=[step*p for p in (A,B,C,F)]
    m=int(state is None)
    if m:
        v=power*D[1]
        state=(acb(1),acb(0)) if first else (b[0]/(v-a[0]),acb(1))
        need(D[0].contains(0) and c[0].contains(0) and
             (a[0]-v if first else f[0]-v).contains(0),'indicial')
        need(abs(v-a[0])>0 or first,'germ denominator')
    else:
        power=acb(0)
    # At a germ m=1, elsewhere m=0. L includes all convolution lags.
    L=1+max(a.degree(),b.degree(),c.degree(),f.degree(),D.degree()-1)
    stencil=[(a[j+m-1],b[j+m-1],c[j+m-1],f[j+m-1],D[j+m]) for j in range(1,L+1)]
    def norm(aa,bb,cc,ff):
        return max((abs(aa)+abs(bb)*scale).upper(),(abs(cc)/scale+abs(ff)).upper())
    # For n>N these two bounds sandwich the recurrence divided by n.
    worst=abs(D[m])*(1-abs(power)/(N+1))-m*norm(a[0],b[0],c[0],f[0])/(N+1)
    total=sum((norm(aa,bb,cc,ff)/(N+1)+abs(dd)*(1+abs(power)/(N+1)))/rho**j
              for j,(aa,bb,cc,ff,dd) in enumerate(stencil,1))
    if not (total<worst and worst>0):
        return None
    terms=[state]
    for n in range(1,N+1):
        u,v=acb(0),acb(0)
        for j,(aa,bb,cc,ff,dd) in enumerate(stencil[:n],1):
            g,l=terms[n-j]
            s=(n-j+power)*dd
            u+=(aa-s)*g+bb*l
            v+=cc*g+(ff-s)*l
        if not m:
            terms.append((u/(n*D[0]),v/(n*D[0])))
        else:
            z=(n+power)*D[1]
            det=(z-a[0])*(z-f[0])-b[0]*c[0]
            need(abs(det)>0,'resonant row')
            terms.append((((z-f[0])*u+b[0]*v)/det,((z-a[0])*v+c[0]*u)/det))
    tail=sum(abs(x)+abs(y)/scale for x,y in terms[-L:])*rho/(1-rho)
    need(scale>0 and scale<=1 and tail.is_finite(),"Taylor norm")
    err=disk(tail)
    out=tuple(sum(col)+err for col in zip(*terms))
    need(all(t.is_finite() for t in out),'nonfinite Taylor continuation')
    return out

def wedge(model):
    eq,left,right,pl,pr=model
    mid=(left+right)/2
    scale=arb(1)/128 if left==1 else arb(1)
    count=0
    starts=[]
    def march(start,power,first):
        nonlocal count
        state=None
        while count<500:
            s=mid-start
            last=True
            for halving in range(40):
                ans=advance(eq,start,s,power,first,state,scale)
                if ans is not None:
                    break
                s=s/2
                last=False
            need(ans is not None,('step size',count,float(start),float(s)))
            if state is None:
                starts.append(halving)
            count+=1
            if last:
                return ans
            state=ans
            start+=s
        raise ArithmeticError('step count')
    u,v=march(left,pl,False)
    w,z=march(right,pr,True)
    return u*z-v*w,(count,*starts)

def exact(g,z):
    pairs=[wedge(model) for model in models(*g,*z)]
    return [v for v,k in pairs],[k for v,k in pairs]

def iv(g,z,ev,step):
    (f,v),(p,q),(u,s)=[ev(g,t) for t in (z,(z[0]+step,z[1]),(z[0],z[1]+step))]
    a,b,c,d=(p-f)/step,(u-f)/step,(q-v)/step,(s-v)/step
    det=a*d-b*c
    need(abs(det)>0,('Jacobian',det))
    return (f,v),(d/det,-b/det,-c/det,a/det)

def polish(g,z):
    def ev(g,t):
        return [v.mid() for v in residual(g,t,234)]
    for _ in range(3):
        (f,v),(a,b,c,d)=iv(g,z,ev,arb('1e-65'))
        z=((z[0]-a*f-b*v).mid(),(z[1]-c*f-d*v).mid())
    return z

def proof(g,z):
    validate_geometry(g)
    need(all(v.is_exact() for v in z),"center must be a point")
    # Enclose the unnormalized wedges over the full outer polydisk.
    f,counts=exact(g,[v+disk(R) for v in z])
    M=sum(abs(v) for v in f)
    def ev(g,t):
        vals,sizes=exact(g,t)
        need([x[1:] for x in sizes]==[x[1:] for x in counts],'germ scaling')
        return vals
    (u,v),(a,b,c,d)=iv(g,z,ev,h)
    A=sum(map(abs,(a,b,c,d)))
    base=abs(a*u+b*v)+abs(c*u+d*v)
    # Cauchy secant and nonlinear errors on the polydisk of radius 2r.
    remainder=A*M*(4*r*h/(R*R*(1-h/R))+16*(r/R)**2)
    need(2*r<R/10 and h<R and base+remainder<r/4, ('bound',float(base),float(remainder),float(M),float(A)))
    return counts,float(base/r),float(remainder/r)

def run():
    raw=json.loads(Path(__file__).with_name('qnm.json').read_text())
    out={}
    need(set(raw)=={'.21','.215','.22','II-15','II-20','III-15','III-20'},'case list')
    for key,v in raw.items():
        if key.startswith('.'):
            c,a={'.21':('1.01','.2'),'.215':('1.02','.205'),'.22':('1.03','.21')}[key]
            g=block(key,c,a)
            factor=arb(1)
        else:
            g=geom(int(key.split('-')[1]))
            factor=1+g[2]**2*g[3]
        seed=(acb(*v['omega'])*factor,acb(*v['lam']))
        w,l=polish(g,seed)
        counts,b,t=proof(g,(w,l))
        need(abs(w-seed[0])+r<arb('1e-13') and abs(l-seed[1])+r<arb('1e-13') and w.imag+r<0,'seed')
        if not key.startswith('.'):
            need('ref' in v and len(v['ref'])==2,'missing spectral table pair')
            ref=acb(*v['ref'])
            need(abs(w/factor-ref)+r<arb('1.62e-9') and abs(w-ref)-r>arb('1e-5'),'table frequency')
        def pair(x):
            result=[u.str(66,radius=False) for u in (x.real,x.imag)]
            need(abs(acb(*result)-x)<arb('1e-62'),'printed center')
            return result
        out[key]=dict(omega=pair(w),lam=pair(l),steps=counts,base_ratio=f'{b:.2e}',tail_ratio=f'{t:.2e}')
    return out

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
