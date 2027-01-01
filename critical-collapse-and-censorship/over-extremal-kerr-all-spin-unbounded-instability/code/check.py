"""Cross-precision verification of records, conditional Lean inputs and winding traces."""
from modes import *
from math import factorial as fac
from pathlib import Path
ctx.prec=512
def unique(items):
    out=dict(items)
    assert len(out)==len(items)
    return out
def read(path):
    return json.loads(Path(path).read_text(),object_pairs_hook=unique)
def data(kind,b):
    name=kind+str(b)+'.json'
    d=read(name)
    assert d['bits']==b and 0<d['maxrss_KiB']<950000
    assert d['host']=={256:'run-A',512:'run-B'}[b] and d['flint']=='0.9.0'
    if Path('saved').is_dir():
        # Full replay in the reference environment. Only process memory may change.
        original=read(Path('saved')/name)
        assert 0<original['maxrss_KiB']<950000
        assert dict(original,maxrss_KiB=0)==dict(d,maxrss_KiB=0),name
    return d['results']
def parts(z):
    if ' + ' in z:
        a,b=z.split(' + ')
        return R(a),R(b[:-1])
    if ' - ' in z:
        a,b=z.split(' - ')
        return R(a),-R(b[:-1])
    return (R(0),R(z[:-1])) if z.endswith('j') else (R(z),R(0))
def reconstruct(record,k):
    x,y=parts(record[k])
    z=C(x,y)
    r=R(2)**record['radius_exp2']
    c=C(*parts(record['center'][int(k=='E')]))
    for v,u in ((x,c.real),(y,c.imag)):
        assert v.contains(u+r) and v.contains(u-r) and v.rad()<32*r
    return z,c,r

principal='1 1.000001 1.00499 1.1 e0.1 e0.0014142 k1.4 k1 k1.000001'.split()
edges=('.001,-.84 .001,-1.49 .001,-2.09 .000216,-.84 .0000467,-.84 '
       '.0000101,-.84 .00000218,-.84 .000000471,-.84').split()
births='2223 0223 1223 0112 1112 1113 1213 2213 2224 0214 2214 2324 1315'.split()
def parameters(k,i,rec,b):
    goal,ext={'mode':((100,205),32),'edge':((112,165),55),'post':((110,160),44)}[k]
    g=goal[int(b==512)]
    assert (rec['radius_exp2'],rec['step_exp2'],rec['outer_exp2'])==(-g,4-g,-ext)
    assert rec['order_target']==g+(95 if k=='edge' else 60)
    assert len(rec['rows'])==2
    if k=='mode':
        name=principal[i]
        a=(1+R(name[1:])**2).sqrt() if name.startswith('e') else R(name.lstrip('k'))
        s,m=2,int(not name.startswith('k'))
        if m==0:
            assert parts(rec['center'][0])[0]==parts(rec['center'][1])[1]==0
    elif k=='edge':
        name='throat '+edges[i]
        s=m=2
        a=(1+R(edges[i].split(',')[0])**2).sqrt()
    else:
        s,l,m,N=map(int,births[i//2])
        h=R((-1)**i)/100
        name=f"birth {s} {l} {m} {N} "+rec['delta']
        assert (rec['l'],rec['N'])==(l,N) and abs(R(rec['delta'])-h)<R(2)**(10-b)
        v=N+h
        a=v/(v*v-m*m).sqrt()
        eps=(a*a-1).sqrt()
        w0=h*eps/2
        coeff=R(4)**l*fac(l-s)*fac(l+s)/(fac(2*l+1)*fac(2*l))
        y0=coeff**2*eps**(2*l+2)*w0**(2*l+1)*fac(N+l)/(R.pi()*fac(N-l-1))
        x,y=parts(rec['omega'])
        for field,val in [('real_ratio',x/w0),('growth_ratio',y/y0)]:
            ratio=R(rec[field])
            assert ratio.overlaps(val) and abs(ratio-val)<R('1e-3')
            assert abs(val-1)<R('.00411' if field=='real_ratio' else '.04288')
            assert (val-1)*h>0
        # A perturbation of norm < 1 separates this spherical level.
        u=abs(a*C(x,y))
        assert 2*s*u+u*u<1 and abs(C(*parts(rec['E']))-l*(l+1))<1
    assert (rec['case'],rec['spin'],rec['m'])==(name,s,m)
    assert R(rec['a']).overlaps(a) and abs(R(rec['a'])-a)<R(2)**(16-b)
lookup={}
checks=[]
for k,n in [('mode',9),('edge',8),('post',26)]:
    lo=data(k,256);hi=data(k,512)
    assert len(lo)==len(hi)==n
    for i,(l,h) in enumerate(zip(lo,hi)):
        assert l['spin']==h['spin'] and l['m']==h['m'] and R(l['a']).overlaps(R(h['a']))
        for rec,b in ((l,256),(h,512)):
            parameters(k,i,rec,b)
            for row in rec['rows']:
                M,base,first,diff,higher,K=map(R,row)
                assert M>0 and all(t>=0 for t in (base,first,diff,higher,K))
                assert K<1 and base+first+diff+higher<1
                r0=R(2)**rec['outer_exp2'];h0=R(2)**rec['step_exp2'];r=R(2)**rec['radius_exp2']
                d0=2*M*h0/r0**2/(1-h0/r0)
                g0=2*M/r0*((1-r/r0)**(-3)-1)
                assert base+first+d0+g0<1
                # Consistency only. Upper endpoints are rounded separately.
                for reported,calc in ((diff,d0),(higher,g0),(K,base+first+diff+higher)):
                    assert abs(reported-calc)<R('1e-7')*calc
        for key in ('omega','E'):
            Z,c,r=reconstruct(l,key);z,t,u=reconstruct(h,key)
            assert Z.overlaps(z) and abs(c-t)+u<r
        x,y=parts(h['omega'])
        if k=='mode':
            if h['m']:lookup['pole%d_re'%i]=x
            else:assert x.contains(0) and parts(h['E'])[1].contains(0)
            lookup['pole%d_im'%i]=y
            lookup['pole%d_angular'%i]=parts(h['E'])[0]
            assert y>0
        if k=='edge':
            e=R(h['case'].split(' ')[1].split(',')[0])
            assert R(h['a']).overlaps((1+e*e).sqrt())
            ratio=y/(R(h['a'])-1).sqrt()
            assert R(h['scaled']).overlaps(ratio) and R(l['scaled']).overlaps(ratio)
            assert R('0.113')<ratio<R('0.136') and 0<x<1
            assert R('.8')<(1-x)/e<R('2.2')
            # c=aw lies in a small perturbation of a real self-adjoint operator
            assert abs(R(h['a'])*C(x,y)-1)<R('.003') and abs(C(*parts(h['E']))-R('2.54'))<R('.02')
            lookup['edge%d_rate'%i]=ratio;lookup['edge%d_band'%i]=x
        if k=='post':
            g=R(h['growth_ratio'])
            assert g.overlaps(R(l['growth_ratio'])) and R(h['real_ratio']).overlaps(R(l['real_ratio']))
            assert y*R(h['delta'])>0 and x*R(h['delta'])>0
            assert R('.95')<g<R('1.05')
            lookup['growth%d'%i]=g
    checks.append([k,n,'higher precision disks strictly inside lower precision disks'])
proof=Path('Bounds.lean').read_text().splitlines()
def declaration(prefix):
    return sum(line.startswith(prefix) for line in proof)==1
windows=read('windows.json')
assert len(lookup)==len(windows)==66
for w in windows:
    name,n,den=w['name'],w['n'],w['den']
    x=lookup.pop(name)
    assert R(n)/den<x<R(n+1)/den,(name,x)
    assert declaration('theorem %s (x : ℝ) (h : (%d/%d) ≤ x ∧ x ≤ (%d/%d)) : '%(name,n,den,n+1,den))
checks.append(['Lean intervals',len(windows)])
for key in ('10','11','12','20','21','22'):
    counts=[]
    for b in (256,512):
        a,=data('wind'+key+'_',b)
        t,=data('tail'+key+'_',b)
        assert all((u['s'],u['m'])==tuple(map(int,key)) for u in (a,t))
        assert a['J']==t['J']==7 and t['gap']>0 and t['scaled_min']>0
        assert 3<=t['max_depth']<=10 and t['cells']>=64
        assert 3*t['trials']==4*t['cells']-64
        assert 0<a['max_fraction']<.976 and 0<a['arcs']<=a['calls']
        assert len(a['trace'])==a['angular_cells']
        arcs=0;turns=R(0)
        for row in a['trace']:
            assert sorted(x[0] for x in row)==list(range(7))
            for j,n,v in row:
                assert type(n) is int and n>0 and R(v).rad()<R('1e-12')
                arcs+=n;turns+=R(v)
        assert arcs==a['arcs'] and turns.overlaps(R(a['turns']))
        N=int(turns.unique_fmpz());assert N==a['index'] and abs(turns-N)<R('.001')
        assert declaration('theorem turns%s (n : ℤ) (h : |(n:ℝ)-%d| ≤ 1/1000) : n = %d :='%(key,N,N))
        counts.append([N,arcs])
    assert counts[0][0]==counts[1][0]
    checks.append([key,counts])
for b in (256,512):
    labels=data('labels',b)
    assert [r['case'] for r in labels]==principal+['throat '+e for e in edges]
    assert all(r['l']==2 and 0<r['margin']<math.inf for r in labels)
    a=data('anchors',b)
    assert [(r['s'],r['m'],r['w']) for r in a]==[
        (s,m,str(w)) for s in (1,2) for m in range(3)
        for w in (complex(m*.5,.1),5+2j,1.5+4.2j,-2+2j)]
    assert all(row['count']==7 and 0<=R(row['ratio'])<R('.394') for row in a)
    exact,=data('exact',b)
    edge=exact['edge']
    delta=(R(27)/4-R(edge['E'])).sqrt()
    assert delta.overlaps(R(edge['r'])) and 2<delta<3
    p=R.pi()
    H=(1+(2*p*(delta-2)).exp())/(1+(-2*p*(delta+2)).exp())
    q=(-2*p*delta).exp()
    assert R(edge['central']).overlaps(H.log()*R(2).sqrt()/(4*p))
    assert len(edge['modulated'])==2 and edge['comparison']==[1,1]
    for j,u in zip((1,-1),edge['modulated']):
        assert R(u)>R('.0974') and R(u).overlaps((H*((1+j*q)/(1+j*q/H))**2).log()*R(2).sqrt()/(4*p))
    for i,(m,l,j,n,ratio) in enumerate(exact['grid']):
        assert (m,l,j)==(1+i//8,max(1+i//8,2),2+2*(i%8))
        a=1+R(1)/10**j
        assert l+n<m*a/(a*a-1).sqrt()<=l+n+1
        assert R(ratio).overlaps(n*(2*(a-1)).sqrt()/m)
    checks.append(['radial comparisons',b,168])
a,b=[data("identities",p)[0] for p in (256,512)]
assert a==b and a["tail_pairs"]==119
a,b=[data("exact",p)[0] for p in (256,512)]
assert a["polynomials"]==b["polynomials"]==416 and a["exact_spins"]==b["exact_spins"]==472
assert len(a["grid"])==len(b["grid"])==64
for u,v in zip(a["grid"],b["grid"]):
    assert u[:4]==v[:4] and R(u[4]).overlaps(R(v[4]))
checks.append(["exact grids and conductor identities","pass"])
for name in ('reference.json','cross.json'):
    if Path(name).exists():
        ref=read(name)
        assert ref['host']=='run-A' and ref['bits']==512 and ref['flint']=='0.9.0'
        assert 0<ref['maxrss_KiB']<950000 and checks==ref['results']
print(checks)
if not Path('cross.json').exists():
    emit('cross',checks)

def shifted_angular(s,m,c,E,bits):
    """Frobenius determinant at u=1/8, including derivative scaling."""
    l=max(s,abs(m))
    def column(j):
        a=abs(m-j*s)
        t=1+R(j)/8
        A=E-l*(l+1)+c*c+2*j*s*c
        B=(-2*c*c-2*j*s*c)*t
        D=c*c*t*t
        p,q,r=C(1),C(0),C(0)
        f=p;g=q
        for n in range(4*bits+400):
            v=t*((n*(n+2*l+1)-A)*p-B*q-D*r)/(2*(n+1)*(n+1+a))
            p,q,r=v,p,q
            f+=v;g+=(n+1)*v
            if n>20 and n%8==0:
                M=max(abs(y).upper() for y in (p,q,r))
                if M*(n+8)*32<R(2)**(-bits) and t*(1+R(2*l+1)/n+
                        (abs(A)+2*abs(B)+2*abs(D))/(n*n))<R(3)/2:
                    return widen(f,4*M),j*widen(g,(4*n+24)*M)/t
        raise ArithmeticError('shifted angular tail')
    a,b=column(1);c0,d=column(-1)
    return a*d-b*c0

def second(rec):
    s,m=rec['spin'],rec['m']
    a=R(rec['a'])
    original=[C(*parts(z)) for z in rec['center']]
    w,E=[z.mid() for z in original]
    r=R(2)**(rec['radius_exp2']-1)
    H=R(2)**(rec['outer_exp2']-1)
    h=64*r
    assert r<h<H and all(abs(z.mid()-z)<r/4 for z in original)
    def F(v,u,n=rec['order_target']+8):
        return acb_mat([[shifted_angular(s,m,a*v,u,n)],[radial(s,m,a,v,u,n,True)]])
    f=F(w,E)
    g=(F(w+I*h,E)-F(w-I*h,E))*(1/(2*I*h))
    j=(F(w,E+I*h)-F(w,E-I*h))*(1/(2*I*h))
    D=acb_mat([[g[i,0],j[i,0]] for i in range(2)])
    B=D.mid().inv().mid()
    assert not B.det().contains(0)
    T=B*F(widen(w,H),widen(E,H),95)
    rem=B*D-acb_mat([[1,0],[0,1]])
    worst=R(0)
    for i in range(2):
        M=abs(T[i,0])
        base=abs((B*f)[i,0])/r
        defect=sum(abs(rem[i,k]) for k in range(2))
        d=2*M*(h/H)**2/(H*(1-(h/H)**2))
        v=2*M*((1-r/H)**(-3)-1)/H
        total=base+defect+d+v
        assert total<1,(rec['case'],i,total)
        worst=max(worst,total.upper())
    return float(worst)

if __name__=='__main__' and len(sys.argv)>1:
    if sys.argv[1]!='shifted':raise SystemExit('choose shifted followed by 256 or 512')
    bits=int(sys.argv[2])
    if bits not in (256,512):raise SystemExit('choose 256 or 512')
    ctx.prec=bits
    results=[]
    for group in ('mode','edge','post'):
        for i,rec in enumerate(data(group,bits)):
            results.append(second(rec))
            print('shifted',bits,group,i,results[-1],flush=True)
    print('second inclusions',len(results),'maximum',max(results))
