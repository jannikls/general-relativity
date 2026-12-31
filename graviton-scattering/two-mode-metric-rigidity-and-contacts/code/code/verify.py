"""Standard library verifier, independent of SymPy/FLINT. Run at project root."""
from pathlib import Path
from decimal import Decimal as D, localcontext
import ast,hashlib,itertools,json,math,re,sys
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def det(rows):
    a=[list(r) for r in rows];n=len(a);sign=old=1
    assert n and all(len(r)==n for r in a)
    for k in range(n-1):
        j=next(j for j in range(k,n) if a[j][k])
        if j!=k:a[k],a[j]=a[j],a[k];sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j],rem=divmod(a[i][j]*a[k][k]-a[i][k]*a[k][j],old)
                assert rem==0
        old=a[k][k]
    return sign*a[-1][-1]
def rank(rows):
    a=[list(map(int,r)) for r in rows];d=0
    if not rows:return 0
    for j in range(len(a[0])):
        idx=next((k for k in range(d,len(a)) if a[k][j]),None)
        if idx is None:continue
        a[d],a[idx]=a[idx],a[d]
        for k in range(d+1,len(a)):
            t=[a[d][j]*x-a[k][j]*y for x,y in zip(a[k],a[d])]
            g=math.gcd(*t) or 1
            a[k]=[x//g for x in t]
        d+=1
    return d
def independent_indices(rows):
    # Greedy row pivots, also used on the transpose for column pivots.
    basis=[]
    for i,row in enumerate(rows):
        if rank(basis+[row])>len(basis):
            basis.append(row)
            yield i

def check_displayed_ball(field,value):
    pieces=field.strip('[]').split('+/-')
    assert len(pieces) in (1,2)
    mid=D(pieces[0])
    radius=D(pieces[1]) if len(pieces)==2 else D(0)
    assert mid.is_finite() and radius.is_finite()
    assert abs(mid-value)<=radius<=max(abs(value),D(1))*D('1e-15')

def arb_values(log,determinant):
    # Independent decimal sanity check of the short printed enclosures.
    # This is separate from the C++ interval certification.
    with localcontext() as ctx:
        ctx.prec=140
        for bits in (256,512):
            heading=f'precision {bits} bits\n'
            assert log.count(heading)==1
            block=log.split(heading)[1].split('PASS\n')[0]
            assert block.count('343 triples')==1
            samples=re.findall(r'^Taub r=(\d+) n=(\d+)/(\d+) even=(.*?) odd=(.*)$',block,re.M)
            assert [(r,n,d) for r,n,d,_,_ in samples]==[('1','0','1'),('2','0','1'),('1','1','2'),('1','1','3')]
            for r,n,d,e,o in samples:
                r,n=D(r),D(n)/D(d)
                rho=r*r+n*n
                check_displayed_ball(e,9*n*(r*r-n*n)/rho**3)
                check_displayed_ball(o,-9*(r**4-6*r*r*n*n+n**4)/(4*r*rho**3))
            modes=re.findall(r'^mu=(-?\d+) Y=(\d+) Re k=(.*?) q=(.*?) growth=(.*?) growth\^3/\|q\|=(.*)$',block,re.M)
            assert [(int(mu),int(y)) for mu,y,*_ in modes]==list(itertools.product((1,-1),(10,1000,10**6,10**9)))
            for mu,y,*fields in modes:
                mu,y,c=D(mu),D(y),D('0.1')
                x=((y*y-(2+c/y)/mu)/3).sqrt()
                q=(mu*(x**3-3*x*y*y)+2*x-c)/(2*D(2).sqrt())
                growth=D(2).sqrt()*y
                for field,value in zip(fields,(x,q,growth,growth**3/abs(q))):
                    check_displayed_ball(field,value)
            result,=re.findall(r'^11x11 projected joint minor: (.*?) encloses exact integer, excludes zero$',block,re.M)
            check_displayed_ball(result,D(determinant))

def contacts():
    table={}
    minors={}
    for key,c in json.loads(Path('logs/contact.json').read_text()).items():
        w,a,b,N=ast.literal_eval(key);n=a+b
        d,r,l,h=c['ranks'];assert sum(c['euler'])==d and w==2*n+N and d==h
        def br(x,y):return x[0]*y[1]-x[1]*y[0]
        M=[]
        for pt in c['points']:
            assert not any(sum(x[i]*y[j] for x,y in zip(*pt)) for i,j in itertools.product(range(2),repeat=2))
            row=[]
            for e in c['edges']:
                deg=[sum(i in edge for edge in e[0])-sum(i in edge for edge in e[1]) for i in range(n)]
                assert deg==[4]*a+[-4]*b and sum(map(len,e))==w
                val=0
                for pi in itertools.permutations(range(a)):
                    for pj in itertools.permutations(range(a,n)):
                        p=pi+pj
                        val+=math.prod(br(sp[p[i]],sp[p[j]]) for sp,edges in zip(pt,e) for i,j in edges)
                row.append(val)
            M.append(row)
        assert M==c['genericRows'] and det(M)==int(c['minor'])!=0
        assert rank(c['ppRows'])==r and rank(c['planeRows'])==l
        if not b:assert rank(c['hardRows'])==h
        for label,dim in zip(('generic','pp','plane','hard'),c['ranks']):
            if dim==0 or (b and label=='hard'):continue
            rows=c[label+'Rows']
            ii=list(independent_indices(rows))
            jj=list(independent_indices(list(zip(*rows))))
            assert len(ii)==len(jj)==dim
            key=f'{label}_{w}_{a}_{b}'
            assert key not in minors
            minors[key]=[[rows[i][j] for j in jj] for i in ii]
        old=table.setdefault(w,[0]*4)
        for i,k in enumerate(c['ranks']):old[i]+=(1+(a!=b))*k
    assert table=={8:[3,3,3,3],10:[7,1,1,7],12:[19,6,3,19],14:[43,8,1,43]}
    print('independent unsimplified orbit sums, minors and row ranks',table)
    return minors

def main():
    if sys.flags.optimize:raise ValueError('Run without -O')
    minors=contacts()
    stream=iter(Path('logs/contact-minors.txt').read_text().split())
    assert int(next(stream))==50
    for _ in range(50):
        name=next(stream);n=int(next(stream));expected=int(next(stream))
        assert 1<=n<=6
        matrix=[[int(next(stream)) for _ in range(n)] for _ in range(n)]
        assert matrix==minors.pop(name) and det(matrix)==expected!=0
    assert not minors
    assert next(stream,None) is None
    print('50 exact contact minors checked independently')
    d,*raw=Path('logs/minor.txt').read_text().splitlines()
    m=[list(map(int,r.split())) for r in raw]
    assert m==json.loads(Path('logs/selected.json').read_text()) and det(m)==int(d)!=0
    assert rank(m[:-1])==10 and all(row[4]==0 for row in m[:-1])
    print('independent joint minor',d)
    lean=Path('logs/lean.txt').read_text()
    assert 'version 4.37.1' in lean
    assert lean.count('REJECTED ')==13 and lean.count('mutation rejection rc=1')==1
    assert 'sorryAx' not in lean and 'warning:' not in lean
    assert not any('error:' in line and not re.search(r'(Bad|Order|Difference|Minor)\.lean:',line) for line in lean.splitlines())
    proofs=0
    for p in sorted(Path('lean').glob('*.lean')):
        txt=p.read_text()
        assert sha(p)+'  '+str(p) in lean
        assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',txt)
        names=re.findall(r'^#print axioms ([\w.]+)',txt,re.M)
        assert sorted(name.split('.')[-1] for name in names)==sorted(re.findall(r'^theorem (\w+)',txt,re.M))
        for name in names:
            assert "'"+name+"' depends on axioms: [propext, Classical.choice, Quot.sound]" in lean or "'"+name+"' does not depend on any axioms" in lean
        proofs+=len(names)
    assert proofs==83
    print('Lean',proofs,'theorems, all source hashes and axiom lists verified, 13 mutations rejected')
    for host in ['A','B','C']:
        a=Path('logs/arb-'+host+'.txt').read_text()
        arb_values(a,int(d))
        assert sha('code/arb.cpp') in a and sha('logs/minor.txt') in a
        assert sha('logs/contact-minors.txt') in a and a.count('contact minors checked: 50')==2
        assert 'std::thread' in a
        assert a.count('PASS\n')==2 and all('precision '+str(n)+' bits' in a for n in (256,512))
        assert a.count('excludes zero')==2 and a.count('growth^3/|q|')==16
        if host=='B':
            assert 'limit KiB: 1800000' in a and max(map(int,re.findall(r'peak (\d+) KiB',a)))<1800000
        print('remote checks',host,'256 + 512 bits')
    faults=Path("logs/faults.txt").read_text().splitlines()
    for bits in (256,512):
        tests=[line for line in faults if line.startswith(str(bits)+" ") and " REJECT " in line]
        assert len(tests)==len(set(tests))==63
        for key in ("duplicate label","trailing contact token","trailing joint token"):
            assert any(line.startswith(str(bits)+" "+key+" REJECT ") for line in tests)
    print("120 numerical and six additional structural rejections")
    if Path("SHA256SUMS").is_file():
        files={str(f) for f in Path('.').rglob('*') if f.is_file() and str(f) not in ('SHA256SUMS',)}
        hashes={line.split('  ',1)[1]:line[:64] for line in Path('SHA256SUMS').read_text().splitlines()}
        assert len(hashes)==len(Path('SHA256SUMS').read_text().splitlines())==len(files)
        assert files==set(hashes) and all(sha(f)==h for f,h in hashes.items())
        print('manifest',len(files),'entries, no extra files')
    else: raise ValueError("missing SHA256SUMS")
    print('PASS')
if __name__=='__main__':main()
