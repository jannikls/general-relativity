if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
"""Audit exact row entries, matrices, rank metadata and Lean literal data."""
from exact import *
from characters import verify,tsv
import re,sys,csv,json,ast
from pathlib import Path
import flint as ft
ft.ctx.threads=1
def check_rows(host,dims):
    base=Path('planes/evidence',host)
    with open('planes/RESULTS.tsv') as f: table=list(csv.reader(f,delimiter='\t'))[1:]
    count=0
    balls=[]
    keys=set()
    for rec in table:
        w,m,b,mult,n,r=map(int,rec[:6])
        key=w,m,b
        assert dims[key]==n and mult==1+(2*b!=m)
        keys.add(key)
        z=json.loads((base/f'm{w}_{m}_{b}.json').read_text())
        assert z['key']==list(key) and z['D']==len(z['graphs'])==n
        G=z['graphs']
        list(validate(G,*key))
        for name in ['generic','growth']+(['legacy'] if w==14 else []):
            d=z[name]
            rows=d['rows']
            assert len(d['tags'])==len(rows)==(n if name=='generic' else r if name=='growth' else int(rec[6]))
            for ref,t in zip(rows,d['tags']):
                if name=='generic': soft,bits,deg=t,[1]*(m-b)+[0]*b,0
                else:
                    soft,bits,deg=t
                    assert deg>=(5 if name=='legacy' else m-aligned(soft))
                assert coefficient(G,*key,soft,bits,deg)==ref,(key,name,t)
                count+=1
            det=checkmat(rows)
            if len(rows)==n:
                assert det==int(d['det'])!=0
                balls.append((rows,det))
            else: assert d['det'] is None
        null=z.get('null',[])
        assert len(null)==n-r
        checkmat(null)
        for vec in null:
            assert len(vec)==n and all(math.sumprod(row,vec)==0 for row in z['growth']['rows'])
            if m==8:
                for v,g in zip(vec,G):
                    if v: assert len(blocks(g))==3
            else: assert key==(16,7,0)
        print('planes',key,'columns',n,'growth',r,'legacy',rec[6],'null',null)
    assert keys=={(w,m,b) for (w,m,b),n in dims.items() if w>=8 and n and 2*b<=m and (w<18 or m<=5)}
    assert (len(keys),count,len(balls))==(48,357,98)
    print(host,'signed radix reconstructed',count,'tagged rows. Square witnesses',len(balls))
    return balls
def normcheck(balls):
    from flint import arb,acb,arb_mat,acb_mat,fmpq
    for bit in (256,512):
        ft.ctx.prec=bit
        prec=bit
        for rows,ref in balls:
            # Flip both indices to change the pivot order.
            d=arb_mat([r[::-1] for r in rows[::-1]]).det()
            assert d.contains(ft.fmpz(ref)) and not d.contains(0)
            prec=min(prec,d.rel_accuracy_bits())
        tests=0
        for i,j,n in it.product(range(-4,5),range(-4,5),[-11,-1,1,7]):
            if i==0==j: continue
            p=acb(fmpq(i,7),fmpq(j,9))
            z=acb(fmpq(3-j,11),fmpq(i+7,13))
            k=arb(n)/5
            t=k*z*p*p/p.conjugate()
            x=abs(p*z*k)**2
            y=p**3*z**2*z.conjugate()*k**3
            W=acb_mat([[-t,1-x],[1,t.conjugate()]])
            gram=W.conjugate().transpose()*W
            goal=acb_mat([[1+x,y.conjugate()],[y,x*x-x+1]])
            rot=acb(fmpq(3,5),fmpq(4,5))
            pp=p*rot
            err=[W.det()+1,gram.det()-1,*list((gram-goal).entries()),
                 k*pp**2*rot*z/pp.conjugate()-rot**4*t,
                 (-p)/(-z)-p/z,abs(1/z)**2*2-2/abs(z)**2]
            assert all(v.contains(0) and abs(v).upper()<arb(2)**(60-bit) for v in err)
            assert all(gram[a,a].real>0 for a in range(2)) and abs(p/z)>0
            tests+=1
        assert tests==320
        print('Arb',bit,'reversed determinants',len(balls),'least relative bits',prec,'complex matrix checks',tests)
def reps(dims):
    lean=Path('screens/lean/Matrices.lean').read_text()
    literals={k:json.loads(v) for k,v in re.findall(r'def (\w+) : (?:Grid|ℤ) := (.*?)(?=\n(?:def |theorem ))',lean,re.S)}
    assert len(literals)==3*84
    records={}
    rows=0
    for z in json.loads(Path('screens/data/screens.json').read_text()):
        key=w,m,b=tuple(z[k] for k in ('w','m','b'))
        n=dims[key]
        assert key not in records and z['n']==n==len(z['graphs'])
        records[key]=z
        list(validate(z['graphs'],*key))
        for lab in ['fourth','augmented']:
            tag=lab[0].upper()+'_'+'_'.join(map(str,key))
            U,V,D=[literals.pop(s+'_'+tag) for s in 'UVD']
            d=z[lab]
            M=d['rows']
            assert len(U)==len(V)==len(M)==len(d['tags'])==n and all(len(r)==n for r in U+V+M)
            assert V==list(map(list,zip(*M))) and D>0
            assert all(math.sumprod(u,v)==D*(i==j) for i,u in enumerate(U) for j,v in enumerate(V))
            assert checkmat(M)==int(d['det'])!=0
            for i,((soft,bits,c,deg),ref) in enumerate(zip(d['tags'],M)):
                if lab=='fourth': assert (c,deg)==(0,4)
                else:
                    assert 0<c<=aligned(soft)
                    if i<d['old']: assert deg>=m-c
                    else: assert (m-c,deg)==(5,4)
                assert coefficient(z['graphs'],*key,soft,bits,deg,regular=True)==ref
                rows+=1
            print('inverse',tag,'n',n,'positive scale bits',D.bit_length(),'UA=dI')
    assert not literals and rows==246 and len(records)==42
    assert set(records)=={(w,m,b) for (w,m,b),n in dims.items() if n and 8<=w<=16 and 2*b<=m}
    print('All 84 inverses and',rows,'representative rows verified')
    return records
def full(dims,records):
    ledger=tsv('ranks')
    ops=tsv('operators')
    tags={x['row']:x for x in tsv('probes')}
    assert len(tags)==296 and len(ops)==148 and len(ledger)==39
    lean=Path('screens/lean/Inputs.lean').read_text()
    geo={k:ast.literal_eval(s.replace('⟨','(').replace('⟩',')').replace('true','True').replace('false','False'))
          for k,s in re.findall(r'def g_(\d+_\d+) : Geometry := ⟨s_16_\1,(\s+.*?⟩)\n',lean,re.S) for s in ['('+s]}
    ops_by_key={}
    for x in ops:
        k=int(x['m']),int(x['b'])
        assert int(x['a'])==k[0]-k[1] and int(x['D'])==16-2*k[0]
        g=[[[int(i),int(j)] for i,j in x[z].split()] if x[z]!='-' else [] for z in ('angle','square')]
        assert list(validate([g],16,*k))[0]==list(map(int,x['per_leg'].split(',')))
        ops_by_key.setdefault(k,[]).append(g)
    names=[x['column'] for x in ops]
    assert len(set(names))==148
    totals=[0]*6
    for lab in ['fourth','augmented']:
        file=Path('screens/data',lab+'.tsv')
        with file.open() as f:
            src=csv.reader(f,delimiter='\t')
            assert next(src)==['probe']+names
            mat=[]
            kept=[]
            product=1
            for z,k in zip(ledger,[(m,b) for m in range(3,9) for b in range(m+1)]):
                m,b=k
                assert (int(z['m']),int(z['b']),int(z['D']),int(z['a']))==(m,b,16-2*m,m-b)
                n=dims[16,m,b]
                assert n==int(z['dim'])==int(z[lab])
                if lab=='fourth': totals[m-3]+=n
                G=ops_by_key.get(k,[])
                assert len(G)==n
                words,generic,plane,extra=geo[f'{m}_{b}']
                assert words==[tuple([8*i+j for i,j in edges] for edges in g) for g in G]
                rays=generic if lab=='fourth' else plane+extra
                assert len(rays)==n and len(plane)==int(z['plane'])
                start=len(mat)
                part=[]
                for idx,ray in enumerate(rays):
                    row,*data=next(src)
                    assert row==lab[0].upper()+'_'+names[len(mat)]
                    probe=tags.pop(row)
                    dual=probe['chart']=='dual'
                    bits=list(map(int,probe['hard_first_bits']))
                    soft=json.loads(probe['soft'])
                    c,deg,e=[int(probe[i]) for i in ['c','balanced','raw']]
                    assert ray==(dual,bits,[tuple(map(tuple,t)) for t in soft],c,e,deg)
                    assert e==deg-(4 if not dual else -4)*(bits[0]-bits[1])
                    assert dual==(2*b>m) and probe['chart'] in ('standard','dual')
                    A=list(map(int,data))
                    if lab=='fourth': assert (probe['kind'],deg,c)==('general',4,0)
                    else:
                        assert 1<=c<=m-2 and aligned(soft[:c])==c and deg>=4
                        if idx<len(plane):
                            assert deg>=m-c and probe['kind']=='plane'
                            kept.append(A)
                        else: assert (m-c,deg,probe['kind'])==(5,4,'added')
                    out=coefficient(G,16,m,b,soft,bits,deg,dual,True)
                    assert A==[0]*start+out+[0]*(148-start-n)
                    mat.append(A)
                    part.append(out)
                assert checkmat(part)==int(z['det_'+lab])
                product*=int(z['det_'+lab])
                if n: assert part==records[16,m,min(b,m-b)][lab]['rows']
                if lab=='augmented' and extra:
                    assert len(extra)==1
                    x=[-5,3] if m==7 else ([0,-1] if n==2 else [1])
                    if m==8:
                        for v,g in zip(x,G):
                            if v: assert len(blocks(g))==3
                    response=[math.sumprod(r,x) for r in part]
                    assert response[:-1]==[0]*(n-1) and response[-1]
                    print('lost',k,x,'augmented response',response)
            assert next(src,None) is None and len(mat)==148
        rank,det=eliminate(mat)
        assert rank==148 and det==product and ('determinant '+str(det)+'\n') in Path('screens/logs/export.log').read_text()
        print(lab,'rank Q',rank,'digits',len(str(abs(det))),'signed determinant',det)
        if kept: assert len(kept)==eliminate(kept)[0]==140
        for p in primes:
            assert eliminate(mat,p)==(148,det%p)
            if kept: assert eliminate(kept,p)[0]==140
            print(lab,'mod',p,'rank 148 residue',det%p,'retained rank',140 if kept else '-')
    assert not tags and totals==[0,9,36,76,16,11]
    print('Expanded rows, geometry and sector totals',totals,'verified')
if __name__=='__main__':
    dims=verify()
    normcheck(check_rows(sys.argv[1],dims))
    full(dims,reps(dims))
    print('PASS')
