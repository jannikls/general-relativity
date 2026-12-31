"""Reconcile raw amplitudes, predictions, and printed tables. Check the recorded solutions without overwriting the data."""
from pathlib import Path
import re, json, csv,hashlib,sys,io
if not __debug__: raise RuntimeError("Enable assertions")
from decimal import Decimal
from flint import ctx, arb as A, acb as C
from finite import grid,coeffs,lam,I
R=Path(__file__).resolve().parents[1]
T=R.parent
ctx.prec=620
hosts=['arm64','x86_a','x86_b']
bits=(256,512)
def data(name):return list(csv.DictReader((T/name).open()))
def log(tag,h):
    s=(R/'logs'/f'{tag}-{h}.log').read_text()
    assert s and 'Traceback' not in s
    for digest,file in re.findall(r'^(\w{64})  (\w+\.py)$',s,re.M):
        assert hashlib.sha256((R/'scripts'/file).read_bytes()).hexdigest()==digest
    return s
def num(pair):return C(A(pair[0]),A(pair[1]))
def delta(x,y):return abs(x-y).upper()
def box(x): # One printed last place, for numbers without radii.
    return A(str(x),str(Decimal(1).scaleb(Decimal(x).as_tuple().exponent)))
def pair_box(a,b):return C(box(a),box(b))
def fit(z):return (z[0]-20*z[1]+100*z[2])/81
def show(z):return z.str(17,radius=False)
def pred(tab,k):
    field,i,j,c,f=grid()[k]
    w=A(f)/100
    if field in ('EE','BB'):
        r,t=tab['Z' if field=='EE' else 'B',2,f]
        a=-A(18)/25*abs(t)**2
        return C(a),C(a),C(w),[abs(t)**2,a*w,-6*a*w]
    m=field=='EM'
    r,t=tab['M' if m else 'Z',i,f]
    z,u=tab['M' if m else 'B',j,f]
    L=(-1)**c-r*z.conjugate()
    H=(-1)**c*t*u.conjugate()
    if m:
        a,b,d=lam(i),lam(j),lam(c)
        K=-2*I*w*(a*(b+d-a)+b*(a+d-b))/(d*(d-2))
    else:K=I*w*coeffs(i,j,c)[2]/lam(c)
    return L,H,K,[abs(u)**2,L.real,-L.imag]+([L.real/abs(u)**2] if i==j else [])
allwaves={}
for h in hosts:
    s=log('independent',h)
    for p in bits:
        table={}
        for line in s.splitlines():
            if line.startswith(f'WAVE {p} '):
                _,_,kind,l,f,vals=line.split(maxsplit=5)
                coords=json.loads(vals)
                table[kind,int(l),int(f)]=num(coords[:2]),num(coords[2:])
        assert len(table)==30 and f'PASS {p} 30 waves' in s
        allwaves[h,p]=table
base=allwaves['arm64',512]
for table in allwaves.values():
    for key in base:
        assert all(x.overlaps(y) for x,y in zip(base[key],table[key]))
print('Three hosts x two precisions x 30 independent complex scattering pairs overlap at printed precision')
up=(T/'rounding.md').read_text()
rows=[z for z in up.split('### 4.4 Rigorous enclosures')[1].split('**What is enclosed:**')[0].splitlines() if re.match(r'^\| [0-9]',z)]
for row,k in zip(rows,[2,6,10,12,16,18],strict=True):
    vals=row.replace('−','-').replace('×10⁻⁶','e-6').strip('|').split('|')
    L,H,K,bl=pred(base,k)
    for v,z in zip(vals[1:],(bl[0],L.real,L.imag),strict=True):
        assert abs(z-A(v.strip()))<A(str(Decimal(5).scaleb(Decimal(v).as_tuple().exponent-1)))
print('All 18 upstream rounded fields inside half a last place')
ca,ref=data('cases.csv'),data('refinement.csv')
assert len(ca)==len(ref)==34
measures={}
for suite,n,first in [('logs',28,0),('odd_logs',6,28)]:
    for h in hosts:
        parent=T/suite/h
        if h=='x86_a':
            matches=re.findall(r'(sanitize_512_\d+.log) 0 (\w{64})',(parent/'exit-replay.txt').read_text())
            assert len(matches)==n
            for name,dig in matches:
                assert hashlib.sha256((parent/name).read_bytes()).hexdigest()==dig
                assert (parent/name).read_bytes()==(T/suite/'x86_b'/name).read_bytes()
        for p in bits:
            for k in range(first,first+n):
                odd=k>=28
                field,i,j,c,f=grid()[k]
                D,H,K,bl=pred(allwaves[h,p],k)
                entry=ca[k]
                assert (entry['id'],entry['field'],int(Decimal(entry['Mw'])*100),int(entry['i']),int(entry['j']),int(entry['c']))==(('odd' if odd else '')+str(k-first),'ZZ' if field=='EE' else field,f,i,j,c)
                for z,pre in [(D,'expected_'),(H,'antipodal_')]:
                    assert delta(z,num([entry[pre+'re'],entry[pre+'im']]))<A('1e-20')
                for build in ['release','sanitize']:
                    path=parent/f'{build}_{p}_{k-first:02d}.log'
                    tx=path.read_text()
                    assert tx.startswith(f'ARB {p} ') and tx.endswith(f'PASS {k-first}\n')
                    balls=list(map(A,re.findall(r'\[[^\]]+\]',tx)))
                    assert len(balls)==len(bl) and all(t.overlaps(v) for t,v in zip(balls,bl)),(path,balls,bl)
                    if not odd:
                        cert=[A(v) for v in re.search('^CERT (.+)$',tx,re.M)[1].split()]
                        u,v=allwaves[h,p]['M' if field=='EM' else 'Z',i,f]
                        x,y=allwaves[h,p]['M' if field=='EM' else 'B',j,f]
                        assert max(delta(m,z) for m,z in zip(cert,[w for z in (u,x,v,y) for w in (z.real,z.imag)],strict=True))<A('1e-23')
                    raw=[z.split() for z in tx.splitlines() if z.startswith('RAW ')]
                    assert [int(r[1]) for r in raw]==[10**6,10**7,10**8]
                    out=fit([num(r[2:4]) for r in raw])
                    dx=delta(out/K,D)
                    assert dx<A('1.60e-11') and abs(dx-A(entry['error']))<A('2e-17')
                    assert delta(out/K,num([entry['re'],entry['im']]))<A('2e-17')
                    measures[h,p,build,k]=(out,dx,num(raw[-1][2:4]))
print('408 archived runs verified including signed factors, independent ball overlaps, 34 replay digests and raw extrapolations')
for group,ks in [('axial',range(25)),('Maxwell',range(25,28)),('odd',range(28,34))]:
    print('archived maximum',group,show(max(z[1] for key,z in measures.items() if key[-1] in ks)))
def cross(M,k,V,U):
    def val(j):return U*M[j].real+V*M[j].imag
    return val(k)*3/A(5).sqrt(),val(k+1)
pol=data('polarizations.csv')
assert len(pol)==50
errs=[]
for q,row in enumerate(pol):
    k=(q//5)*2
    a,b=cross({j:measures['arm64',512,'release',j][0] for j in (k,k+1)},k,int(row['V']),int(row['U']))
    r=a+30*A(5).sqrt()*b
    assert abs(r-A(row['residual']))<A('2e-17')
    assert abs(a-A(row['S20_over_sqrt4pi_div3']))<A('1e-17') and abs(b-A(row['S40_over_sqrt4pi_div3']))<A('1e-17')
    assert (row['ratio']=='undefined')==b.contains(0)
    if not b.contains(0):assert abs(a/b-A(row['ratio']))<A('1e-11')
    errs.append(abs(r).upper())
print('50 polarizations, maximum residual',show(max(errs)))
def parse_volume(h):
    s=log('volume',h)
    result={}
    for part in s.split('ARB ')[1:]:
        lines=part.splitlines()
        p=int(lines[0].split()[0])
        odd=lines[1].startswith('ODD')
        k=int(lines[1].split()[1])+(28 if odd else 0)
        raw=[l.split() for l in lines if l.startswith('RAW ')]
        assert [int(z[1]) for z in raw]==[10**8,10**9,10**10]
        assert any(l==f'PASS {k%28}' for l in lines)
        result[p,k]=[num(z[2:4]) for z in raw]
    assert len(result)==68
    return result
vol={h:parse_volume(h) for h in hosts}
def parse_finite(h):
    s=log('green',h)
    result={}
    for l in s.splitlines():
        if l.startswith('GREEN '):
            _,p,k,e,z=l.split(maxsplit=4)
            result[int(p),int(k),int(e)]=num(json.loads(z))
    assert len(result)==204
    return result
def analyze(h,green=None):
    for p in bits:
        results=[]; spread=[]; measurements={}
        for k,r in enumerate(ref):
            D,H,K,bl=pred(allwaves[h,p],k)
            replay=vol[h][p,k]
            first=measures[h,p,'release',k][2]
            assert delta(replay[0],first)<A('1e-17')
            if p==512:
                for idx,z in enumerate(replay[1:],9):
                    key=f'W_1e-{idx}_S_'
                    assert pair_box(r[key+'real'],r[key+'imag']).overlaps(z)
                assert pair_box(r['new_limit_real'],r['new_limit_imag']).overlaps(fit(replay)/(K if k<28 else 1))
            data=[green[p,k,e] for e in range(8,11)] if green else replay
            spread.append(max(delta(u,v) for u,v in zip(data,replay)))
            out=measurements[k]=fit(data)
            err=delta(out/K,D)
            results.append(err)
            assert err<A('2.81e-15'),(h,p,k,err)
            assert abs(err-A(r['smaller_W_error']))<A('5.1e-23'),(h,p,k,err)
            if h=='arm64' and p==512:
                print('case',k,grid()[k],(out/K).str(23),'abs diff',show(err))
        worst=results.index(max(results))
        print(('independent' if green else 'rebuilt'),h,p,'34 worst',worst,'abs',show(max(results)),'by class',*[show(max(g)) for g in [results[:25],results[25:28],results[28:]]],('max |raw-rebuild| '+show(max(spread)) if green else ''))
        if green:assert max(spread)<A('1e-22')
        checks=[]
        for k in range(0,20,2):
            for V,U in [(1,0),(0,1),(3,4),(-4,3),(0,0)]:
                a,b=cross(measurements,k,V,U)
                checks.append(abs(a+30*A(5).sqrt()*b).upper())
        print('refined angular residual',show(max(checks)))
for h in hosts: analyze(h)
if '--replay-only' not in sys.argv:
    for h in hosts:analyze(h,parse_finite(h))
    with io.StringIO(newline='') as dest:
        out=csv.writer(dest)
        out.writerow(['id','field','Mw','i','j','c','units','prediction_re','prediction_im','signed_absorption_re','signed_absorption_im','independent_re','independent_im','abs_difference','max_host_bit_abs_difference'])
        G={h:parse_finite(h) for h in hosts}
        for k in range(34):
            D,H,K,bl=pred(base,k)
            values={(h,p):fit([G[h][p,k,e] for e in range(8,11)])/K for h in hosts for p in bits}
            S=values['arm64',512]
            entry=ca[k]
            out.writerow([entry[z] for z in ('id','field','Mw','i','j','c','normalization')]+[v.str(26,radius=False) for x in (D,H,S) for v in (x.real,x.imag)]+[show(delta(D,S)),show(max(delta(D,x) for x in values.values()))])
        assert dest.getvalue().encode()==(R/'independent-cases.csv').read_bytes()
    print('PASS 612 independent finite integrals, 612 rebuilt, 1224 archived. Measured agreement only.')
