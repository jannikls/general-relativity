if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Insert checks into private copies. Preserve the original output after stripping extra fields."""
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
from pathlib import Path
import subprocess as sp
import sys,os,gzip
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent
W=P.parent
def change(s,a,b,num=1):
    assert s.count(a)==num,(a,s.count(a))
    return s.replace(a,b)
def launch(source,args):
    from native import execute
    return [(o.decode(),e.decode()) for o,e in execute('#include <cassert>\n'+source,args)]
def go(mode):
    os.chdir(W/('radial' if mode!='d' else 'peak'))
    sys.path.insert(0,str(Path.cwd()))
    import run
    if mode=='c':
        src=run.source('kn_exact_cert')
        src=change(src,'bool open(int upper){','bool open(int upper, Box t){')
        src=change(src,'return open(upper);','return open(upper,t);')
        src=change(src,'   opens++;','''   opens++;
   for (I v : {t.x,t.L,t.z,t.d}) for (double d : {v.l,v.h}) {
     assert(d>=0 && d<=1);
     auto y=static_cast<__uint128_t>(d*0x1p64);
     assert(double(y)==d*0x1p64);
     if(d==1)residual<<" 18446744073709551616";
     else residual<<" "<< (unsigned long long)y;
   }''')
        src=change(src,'  auto [x,L,z,d]=t;','''  auto [x,L,z,d]=t;
  for (I v : {x,L,z,d}) assert(v.h>v.l);
  assert(dep<=29 && path>>unsigned(dep-4)==1);''')
        src=change(src,'  path*=2;','''  assert(t.x.h==u.x.l || t.L.h==u.L.l || t.z.h==u.z.l || t.d.h==u.d.l);
  path*=2;''')
        # Monitor failures carrying partial ratio caps and every strict denominator test.
        src=change(src,'if(test.ratio<9)upper=', 'assert(test.ratio>=1); if(test.ratio<9)upper=')
        src=change(src,'if(st.best<0)return true;', 'if(st.best<0){assert(st.best==-1);return true;}')
        result=launch(src,run.args('kn_exact_cert'))
        assert all(not e for _,e in result)
        lines=''.join(o for o,_ in result).splitlines()
        grid=1<<64
        tick=1<<44
        cut=int(.000125*grid)
        assert cut==.000125*grid
        # Independently join actual open boxes to the verified refinement inputs.
        covered={}; wedges=set()
        jobs=[list(map(int,l.split())) for s in run.args('refine') for l in s.splitlines()]
        for x,t in zip(jobs,Path('refine.log').read_text().splitlines(),strict=True):
            i,p,g,*limits=x
            assert list(map(int,t.split()[:3]))==[i,p,g] and t.endswith(' E')
            if g==2:wedges.add(i)
            else:
                assert (i,p,g) not in covered
                covered[i,p,g]=[t*tick for t in limits]
        assert len(covered)==476 and wedges==set(range(104,116))
        actual=set()
        counts=Counter()
        used=set()
        for row,ref in zip(lines,Path('kn_exact_cert.log').read_text().splitlines(),strict=True):
            s=row.split()
            assert s[:12]+s[20::9]==ref.split()
            m,i,p=map(int,s[:3])
            assert len(s)==12+9*int(s[10])
            for start in range(12,len(s),9):
                assert m==1
                path,cap=map(int,s[start+8].split(':'))
                assert 1724404<=cap<=1999457
                v=list(map(int,s[start:start+8]))
                assert all(0<=v[k]<v[k+1]<=grid for k in range(0,8,2))
                counts['raw']+=1
                key=i,p,int(v[6]>=.04*grid)
                if key in covered:
                    bound=covered[key]
                    assert all(bound[k]<=v[k]<v[k+1]<=bound[k+1] for k in range(0,8,2))
                    counts['hull']+=1
                    used.add(key)
                    continue
                assert i in wedges and .78999*grid<=v[4] and .020*grid<=v[6]<v[7]<=.094*grid
                if v[3]<=cut:
                    counts['wedge_only']+=1
                    continue
                if v[2]<cut:
                    v[2]=cut
                    counts['clipped']+=1
                actual.add((i,p,path,cap,*v))
                counts['kept']+=1
        assert used==covered.keys() and counts['hull']==123139 and counts['clipped']==1750 and not counts['wedge_only']
        print('First pass raw binary64 endpoints captured',len(lines),'roots',counts,'L seam integer',cut)
        assert counts['kept']==len(actual)==220479 and counts['raw']==343618
        with gzip.open('open_leaves.csv.gz','rt') as f:
            next(f)
            for s in f:actual.remove(tuple(map(int,s.split(','))))
        assert not actual
        print('PASS bijection to gzip, caps and every endpoint, no collapsed visited box')
    elif mode=='refine':
        src=run.source('refine')
        src=change(src,' Params p(1,x,L,z,',' for(I v : {x,L,z,d})assert(v.l<v.h);\n Params p(1,x,L,z,')
        result=launch(src,run.args('refine'))
        assert not any(e for _,e in result)
        assert ''.join(o for o,_ in result)==Path('refine.log').read_text()
        print('PASS 488 refine inputs, no collapsed visits, same raw bytes')
    elif mode=='d':
        src=run.source()
        src=change(src,'int parts = 0;', 'int parts = 0, degenerate=0;')
        src=change(src,'cnt++;','''if(max(b.l, j/32.)==min(b.h,(j+1)/32.) || max(c.l,k/16.)==min(c.h,(k+1)/16.)){degenerate++; assert(c.h==0 && c.l==0);cerr<<"P "<<job+shards*i<<"\\n";}
cnt++;''')
        src=change(src,'cout << "L "', 'cerr<<"L "<<degenerate<<"\\n"; cout << "L "')
        src=change(src,'void visit(Box t, int depth = 0) {','''void visit(Box t, int depth = 0) {
for(I z : {t.x,t.b,t.c,t.d}) assert(z.l<z.h);''')
        src=change(src,'t.d = k;', 'assert(k.l<k.h); t.d = k;')
        src=change(src,'atlas++;','''for(I v : {t.x,t.b,t.c,t.d}) cerr << hexfloat << v.l << " " << v.h << " ";
cerr<<"\\n"; atlas++;''',2)
        result=launch(src,run.arguments())
        assert ''.join(o for o,_ in result)==Path('certificate.log').read_text()
        lines=''.join(e for _,e in result).splitlines()
        print('native point intersections',sum(int(l.split()[1]) for l in lines if l.startswith('L ')))
        ids=[int(l.split()[1]) for l in lines if l.startswith('P ')]
        assert len(ids)==37 and len(set(ids))==34
        from seams import U,charge
        rows=run.load()[0]
        for idx in set(ids):
            row=rows[idx]
            x,X,l,L,s,S,d,D=row
            bl=charge(row)[0]
            assert (U*U-bl*bl)*U*U < (s*U+2*x*(U-s))**2
        print('PASS all',len(set(ids)),'distinct affected leaves impossible already at c=0')
        disk=[l for l in lines if not l.startswith(('P ','L '))]
        assert len(disk)==175
        from flint import ctx,arb as R
        ctx.prec=256
        largest=R(0)
        for t in disk:
            x,X,b,B,c,C,d,D=[R(float.fromhex(z)) for z in t.split()]
            assert 0<x<X and R('.072')<b<B<R('.092') and 0<=c<C<R('.002') and 0<d<D
            # x - w_c is increasing in x here and decreasing in delta.
            def trial(z,v,y):return (z*z*(1+v)-y*y).sqrt()
            def dev(z,v,y):return z-R('.434792777')-R('.888')*(trial(z,v,y)-R('.448905'))
            g,G=R('1.72440400088e-7'),R('2.00002e-7')
            assert R('.888')**2*(1+D)**2<1+d-(G/x)**2
            assert R('.4454')<trial(x,d,G) and trial(X,D,g)<R('.4524')
            dx=abs(dev(x,D,g)).max(abs(dev(X,d,G)))
            largest=largest.max((dx*dx+G*G).sqrt())
        print('PASS all 175 atlas exits independently, maximum |offset| <=',largest.str(12))
        assert largest<R('4.655e-5')
if __name__=='__main__':go(sys.argv[1])
