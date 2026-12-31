"""Independent field-equation evaluator, including componentwise ball containment."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from lift import *
import flint,platform,sys,time,resource
from itertools import combinations,permutations
from functools import lru_cache
def wedge(frame,terms):
    out={}
    for ix in combinations(a6,3):
        value=K(t.Z)
        for abc,v in terms:
            value+=v*det([[frame[i][j] for j in ix] for i in abc])
        for a,b,c in permutations(ix):
            out[a,b,c]=value if (a-b)*(b-c)*(c-a)>0 else -value
    return out
def equations(g,frame,terms,p4):
    # Christoffels with first index down, then contract. Ricci uses
    # second metric derivatives and products of first-kind symbols.
    gi=inv(g)
    dg={(a,b,c):g[a][b].d(c) for a in a6 for b in a6 for c in a6}
    low={(i,j,k):(dg[i,j,k]+dg[i,k,j]-dg[j,k,i])/2 for i in a6 for j in a6 for k in a6}
    up={(i,j,k):sum(gi[i][l]*low[l,j,k] for l in a6) for i in a6 for j in a6 for k in a6}
    tr=[sum(up[i,i,k] for i in a6) for k in a6]
    grad=[p4.d(i)/p4/4 for i in a6]
    H=wedge(frame,terms)
    # Raise all three indices by changing the exterior basis.
    Hup=wedge(product(frame,gi),terms)
    res={};ric={};rs=K(t.Z);box=K(t.Z);norm=K(t.Z)
    for i in a6:
        for j in range(i,6):
            R=sum(gi[a][b]*(low[b,i,j].d(a)-low[b,i,a].d(j)) for a in a6 for b in a6)
            # d(g^-1) contractions plus connection-square terms
            R+=sum(gi[a][b]*(sum(low[k,i,a]*up[k,b,j]-low[k,i,j]*up[k,b,a] for k in a6)) for a in a6 for b in a6)
            hess=grad[j].d(i)-sum(up[k,i,j]*grad[k] for k in a6)
            stress=sum(H[i,p,q]*sum(g[j][k]*Hup[k,p,q] for k in a6 if k!=p and k!=q)
                       for p,q in combinations(a6,2) if i!=p and i!=q)
            res['E%d%d'%(i,j)]=R+2*hess-stress/2
            ric[i,j]=R;w=gi[i][j]*(1 if i==j else 2)
            rs+=w*R;box+=w*hess;norm+=w*grad[i]*grad[j]
    for i,j in combinations(a6,2):
        res['B%d%d'%(i,j)]=sum(Hup[k,i,j].d(k)+(tr[k]-2*grad[k])*Hup[k,i,j] for k in a6 if k!=i and k!=j)
    res['Phi']=rs+4*(box-norm)-sum(H[ix]*Hup[ix] for ix in combinations(a6,3))/2
    for ix in combinations(a6,4):
        res['dH'+''.join(map(str,ix))]=sum(H[ix[:a]+ix[a+1:]].d(i)*(-1)**a for a,i in enumerate(ix))
    assert len(res)==52
    return res,ric
def reduced(g,res):
    """Horizontal/vertical components for reduction on y,z. Index order t,x,c,phi,y,z."""
    rows=[0,3,4,5,1,2]
    h=inv([[g[i][j] for j in (1,2)] for i in (1,2)])
    C=product(h,[[g[i][j] for j in rows[:4]] for i in (1,2)])
    # P rows are the adapted vectors. T rows are dual covectors.
    P=[{j:K(t.O)} for j in rows]
    T=[dict(row) for row in P]
    for a in range(2):
        for i in range(4):
            P[i][1+a]=-C[a][i]
            T[4+a][rows[i]]=C[a][i]
    out={}
    for i in a6:
        for j in range(i,6):
            out['E%d%d'%(i,j)]=sum(x*y*res['E%d%d'%(min(a,b),max(a,b))]
                                  for a,x in P[i].items() for b,y in P[j].items())
    def form(prefix,ix):
        if len(set(ix))!=len(ix):return K(t.Z)
        sign=(-1)**sum(a>b for k,a in enumerate(ix) for b in ix[k+1:])
        return res[prefix+''.join(map(str,sorted(ix)))]*sign
    from itertools import product as choices
    for name,l,A in [('B',2,T),('dH',4,P)]:
        for ix in combinations(a6,l):
            v=K(t.Z)
            for sel in choices(*(A[i] for i in ix)):
                if len(set(sel))<l:continue
                term=form(name,sel)
                for i,j in zip(ix,sel):term=term*A[i][j]
                v+=term
            out[name+''.join(map(str,ix))]=v
    out['Phi']=res['Phi']
    assert len(out)==52
    return out
systems=json.loads((base/'systems.json').read_text())
def solve(key):
    s=systems[key];ii=s['rows'];jj=s['cols']
    mat=lambda A:flint.acb_mat([[rat(v) for v in row] for row in A])
    A=mat(s['A']);Y=mat(s['rhs']);R=mat(s['output'])
    W=flint.acb_mat([[A[i,j] for j in jj] for i in ii]);Z=flint.acb_mat([[Y[i,j] for j in range(Y.ncols())] for i in ii])
    X=W.solve(Z,algorithm="precond");S=flint.acb_mat(A.ncols(),Y.ncols())
    for i,k in enumerate(jj):
        for j in range(Y.ncols()):S[k,j]=X[i,j]
    check=A*S-Y;F=R*S
    assert all(v.contains(0) for v in check.entries())
    assert all(v.contains(0) and abs(v)<flint.arb(2)**(85-t.ctx.prec) for v in (F-mat(s['result'])).entries())
    print('SOLVE',key,'rank_minor',len(ii),'all_rows',A.nrows(),'Kdiag',F[0,0],F[1,1],'kdiag',F[0,0]/(2*25**5),F[1,1]/(2*25**5),flush=True)
    return S
def case(bits,m,tide,x,c,branch,bad,sol,verbose=True):
    t.configure(bits,m);s=systems[str(m)]
    co=[sol[i,tide] if sol is not None else rat(row[tide]) for i,row in enumerate(s['solution'])]
    start=time.monotonic()
    fields=lift(t.var(rat(x),0),t.var(rat(c),1),s,m,tide,branch,bad,co)
    res,ric=equations(*fields[:4]);checks=fields[4]
    print('CASE',bits,m,'EB'[tide],x,c,'branch',branch,'mutated',bad,'GRS',fields[-1],flush=True)
    a=[v.b[0] for v in res.values()];b=[v.delta() for v in res.values()]
    misses=[n for n,v in res.items() if not v.delta().contains(0)]
    if verbose:
        for n,v in res.items():
            print(n,'base',v.b[0],'linear',v.delta())
    red=reduced(fields[0],res)
    failures=[k for k,v in red.items() if not v.delta().contains(0)]
    assert all(v.b[0].contains(0) for v in red.values()) and bool(failures)==bool(bad)
    if bits:
        rmax=max(abs(v.delta()).upper() for v in red.values())
        if not bad:assert rmax<flint.arb('1e-87' if bits>=384 else '1e-40')
        print('KK52 max_linear',rmax.str(9),'excluded',len(failures))
    else:print('KK52 exact PASS')
    assert all(v.contains(0) for v in a)
    if not bad:assert all(v.delta().contains(0) and v.b[0].contains(0) for v in checks)
    assert bool(misses)==bool(bad),misses
    if bits:
        u=max(abs(v).upper() for v in b); bg=max(abs(v).upper() for v in a)
        lo=max(abs(v.delta()).lower() for v in ric.values());hi=max(abs(v.delta()).upper() for v in ric.values())
        assert lo>0 and hi.is_finite()
        rel=u/lo;lower=max(abs(v).lower() for v in b)/hi
        if bad:assert lower>flint.arb('1e-13')
        else:
            assert rel<flint.arb('9e-141' if bits>=512 else '1e-87' if bits>=384 else '1e-40')
        print('BOUNDS bg',bg.str(7),'lin',u.str(7),'scale_lower',lo.str(7),'ratio_upper',rel.str(7),'ratio_lower',lower.str(7))
    print('PASS 52','excluded',len(misses),'curl_checks',len(checks) if not bad else 0,'seconds',round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':
    if len(sys.argv)<2 or any(x!='0' and (not x.isdecimal() or int(x)<256) for x in sys.argv[1:]):
        raise SystemExit('Specify 0 for exact checks or precision(s) of at least 256 bits.')
    print("worker",sys.version,flint.__version__,platform.machine(),flush=True)
    for bits in map(int,sys.argv[1:]):
        t.configure(bits,2)
        if bits:
            a=flint.arb; last=a(0)
            for n in range(2,2001):
                w=a(2*n*n-1); sharp=n*(n*n-1)/(w*(w.sqrt()+n*a(2).sqrt()))
                assert last<sharp and sharp<a(2).sqrt()/8
                last=sharp
            ceiling=4-2*a(3).sqrt()
            print('SPIN 2..2000 PASS',last,'ceiling',ceiling,'gaps',a(78)/100-ceiling,a(69)/100-ceiling)
        S={k:solve(k) for k in systems} if bits else {'1':None,'2':None}
        for m in (2,1):
            for tide in range(2):
                case(bits,m,tide,'7/3','1/5',1,False,S[str(m)])
                if bits and m==2:
                    case(bits,m,tide,'23/5','-3/7',1,False,S['2'])
                    case(bits,m,tide,'13/2','2/9',0,False,S['2'])
                if bits:case(bits,m,tide,'7/3','1/5',1,True,S[str(m)])
    print('COMPLETE maxrss_native',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
