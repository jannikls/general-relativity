"""Offline consistency checks and numerical comparisons. See README.md."""
import os,sys,hashlib,json,csv,math,re,io,subprocess
from pathlib import Path
from decimal import Decimal as D,getcontext,localcontext
sys.dont_write_bytecode=True
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",GRPROOF_LOCAL_MAX_THREADS="2",
                  VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
root=Path(__file__).resolve().parent
os.chdir(root)
import products as pr, diagnostics as diag, literature as lit, bernstein as bn
import witnesses
getcontext().prec=75
def check(ok,*why):
    if not ok:raise ValueError(*why)
def digest(b):return hashlib.sha256(b).hexdigest()
def rows(p):return list(map(json.loads,Path(p).read_text().splitlines()))
def inventory():
    manifest=Path('SHA256SUMS')
    pairs=[s.split("  ",1) for s in manifest.read_text().splitlines()]
    names={f for _,f in pairs}
    found={str(p) for p in Path('.').rglob('*') if p.is_file() and p!=manifest and '__pycache__' not in p.parts}
    check(names==found and len(names)==len(pairs),'inventory',found^names)
    for h,f in pairs:
        p=Path(f)
        check(not p.is_symlink() and digest(p.read_bytes())==h,'checksum',f)
    print('PASS',len(names),'file hashes and reverse inventory')
def sources():
    for name,count in [('direct',91392),('mixed',135669)]:
        lines=Path(name+'.txt').read_bytes().splitlines()
        n=0
        for line in lines:
            i,j,d,k,l,*z=map(int,line.split())
            check(0<=d<=2 and 0<=k<=22 and 0<=l<=16 and not len(z)%4,'source row')
            for x,y,e,v in zip(*[iter(z)]*4):
                check(0<=x<25 and 0<=y<9 and 0<=e<=4 and abs(v)<30000000,'source monomial')
                n+=1
        check(n==count,'integer terms')

    print('PASS 227061 source monomials')
def evidence():
    grid={json.loads(b)['spin']:digest(b) for b in Path('spins.jsonl').read_bytes().splitlines(keepends=True)}
    runs=rows('grid_runs.jsonl')
    check(len(runs)==101 and len(grid)==96,'grid receipts')
    for flag,n in [(False,96),(True,5)]:
        check(len({r['spin'] for r in runs if r['repeat']==flag})==n,'unique runs')
    for r in runs:
        check(grid[r['spin']]==r['sha256'] and len(r['release'])==4 and r['release']==r['sanitize'],'grid metrics')
    smoke=Path('arm64.log').read_text().strip()
    check(digest((smoke+'\n').encode())=='d14110e77337d8f9f851f80b0b6a78a520fb4c2a47485d1cf90e390e0c360410','smoke')
    solves=0
    files=list(Path('records').glob('*/*.jsonl'))
    check(len(files)==157 and {f.with_suffix('.log') for f in files}==set(Path('records').glob('*/*.log')),'evidence coverage')
    for f in files:
        mode=f.parent.name
        rec=f.with_suffix('.log').read_text()
        lines=rec.splitlines()
        key,stamp,result=lines[0].split()
        check(key==f.stem and lines[1].startswith('x86_64 3.0.1'),'run',f)
        check(re.fullmatch('[a-f0-9]{64}',stamp) and result==digest(f.read_bytes()),'record digest',f)
        check(not any(t in rec for t in ['Traceback','FAILED','runtime error:','ERROR: AddressSanitizer']),'worker error',f)
        if mode in {'points','extra','curve','phase','refine','targets'}:
            check(lines[2]=='smoke '+smoke,'smoke',f)
            hs=re.findall(r'(release|sanitize) stdout ([0-9a-f]{64})',rec)
            check(len(hs)==2 and hs[0][0]=='release' and hs[1]==('sanitize',hs[0][1]),'stdout',f)
            m=[v for v in lines if v.startswith(('Rouche','root error','parent N=','high ell bound='))]
            check(len(m)==8 and m[:4]==m[4:],'radial metrics',f)
            solves+=1

    check(solves==93,'paired checks')
    print('PASS 101 signed-grid receipts, 157 additional result digests and 93 paired output hashes')
def center(pair,d=34):return D(sum(pair))/(2*10**d)
def box(z):
    x,y=z
    check(type(x)==type(y)==int and x<=y,'endpoints',z)
    return y-x
def point(d,old=False):
    a=d['spin']
    sets=['Y','S'] if old else ['Y','S','S5','S6']
    check(0<d['J']<d['N'] and d['K'] in [54,62] and d['L']>300,'settings',a)
    check(sum(isinstance(x,list) for x in d.values())==1+6*len(sets),'fields',a)
    for name,v in d.items():
        if not isinstance(v,list):continue
        check(len(v)==4,'polar')
        for j,t in enumerate(v):
            if t is None:
                check(a=='0' and name[:2] in ['S5','S6'] and j==3 and v[2][0]==0,'phase')
            else:check(box(t)<=(212 if d.get('node') in [4,5,6] and j==3 else 2),'width',name,a)
        x,y,m=map(center,v[:3])
        check(abs((x*x+y*y).sqrt()-m)<D('4e-34'),'norm',name,a)
        if v[3] is not None:check(abs(math.atan2(float(y),float(x))-float(center(v[3])))<2e-14,'arg',name,a)
    w,v=map(center,d['w'][:2]);check(w>0 and v<0,'frequency',a)
    for b in sets:
        for j in (0,1):
            t,x,y=[center(d[b+'_'+k][j]) for k in ('total','dir','mix')]
            check(abs(t-x-y)<D('4e-34'),'add',a)
        for k in ['dir','mix','total']:
            p,q=map(center,d[b+'_psi_'+k][:2]);x,y=map(center,d[b+'_'+k][:2])
            check(abs((w*w-v*v)*p-2*w*v*q-8*x)+abs((w*w-v*v)*q+2*w*v*p-8*y)<D('3e-32'),'curvature',a)
def points():
    old={d['spin']:d for d in rows('spins.jsonl')}
    grid=pr.grid();nodes=pr.nodes()
    gridspins=list(map(D,old))
    check(gridspins==sorted(gridspins) and sum(x<0 for x in gridspins)==33 and
          (gridspins[0],gridspins[33],gridspins[-1])==(D('-.96'),0,D('.999')),'signed grid')
    check(len(old)==96 and len(grid)==29 and set(nodes)==set(range(34)),'spins')
    for d in old.values():point(d,True)
    for a,d in grid.items():
        point(d)
        if a in old:
            for k,v in old[a].items():
                if isinstance(v,list):
                    check(all(max(x[0],y[0])<=min(x[1],y[1]) for x,y in zip(v,d[k])),'overlap',k,a)
    for j in range(1,33):
        d=nodes[j];check(d['node']==j and d['degree']==33,'node',j);point(d)
    for b in 'YS':
        for c in ['dir','total']:
            vals=[d[b+'_'+c][2] for d in list(old.values())[33:]]
            check(all(x[0]>y[1]>0 for x,y in zip(vals,vals[1:])),'sample slope')
    check(Path('point_table.csv').read_text()==pr.point_table(),'point export')
    print('PASS 96 inherited rows, 29 new exact-decimal solves, 32 interior nodes, S54/S64, complex sums and conversion')
def tubes():
    start=-9600000000;seen=[]
    retro=rows('records/tubes/signed.jsonl')
    for r in retro:
        check(start==r['l']<r['u']<=0 and r['glue'] and len(r['wA'])==10,'signed chain')
        check(0<D(r['ratios'][0])<D('.48') and 0<D(r['ratios'][1])<D('.55'),'contraction')
        check(all(start<=D(a)*10**10<r['u'] for a in r['pins']),'pin')
        start=r['u'];seen+=r['pins']
    check(start==0 and len(retro)==116 and seen==[v['spin'] for v in rows('spins.jsonl')[:33]],'signed links')
    parent=list(csv.reader(open('line/path0.csv')))
    for mode in ('ellipse','bounded'):
        cells=sorted(r for p in Path('records',mode).glob('*.jsonl') for r in rows(p))
        last=0
        for k,l,u,norm,low,j in cells:
            check(l==last and int(parent[k][0])<=l<u<=int(parent[k][1]),'hole',k)
            check(0<norm<=42092 and low>5 and 0<=j<=311,'panel',k)
            last=u
        check(last==9990000000 and len(cells)==3340 and {x[0] for x in cells}==set(range(100)),'coverage')
    print('PASS 116 signed tubes, 33 negative pins, two gap-free inventories of 3340 complex boxes on [0,0.999]')
def literature():
    check(lit.comparisons()==tuple(Path(p).read_text() for p in ['comparison.csv','zhang.csv']),'table reproduction')
    if Path('pdf/2410.14529v3.pdf').is_file():
        check(lit.extract('pdf/2410.14529v3.pdf')==Path('fig1.csv').read_text(),'PDF extraction')
    for line in Path('PDFS.sha256').read_text().splitlines():
        h,name=line.split('  ');p=Path('pdf')/name
        if p.exists():check(digest(p.read_bytes())==h,'pdf',p)
    g=lit.load()
    res=lit.fig3.residuals(g)
    check(len(res)==20 and max(max(t[1:3]) for t in res)<D('9e-11') and min(min(t[3:]) for t in res[1:])>D('5e-7'),'Fig3')
    a=list(csv.DictReader(open('comparison.csv')))
    def rms(u,v):return (sum((D(t[u])-D(t[v]))**2 for t in a)/len(a)).sqrt()
    check(len(a)==20 and max(abs(D(t['black'])-D(t['blue'])) for t in a if t['spin']!='0.8')<D('2.6e-10'),'Fig1')
    check(rms('II','blue')<D('3.87e-5')<D('.00032')<rms('II','green'),'fits')
    check(rms('III','bluePhase')<D('.000127')<D('.00058')<rms('III','greenPhase'),'phase fits')
    check(max(abs(D(t['II_Y_pct'])) for t in a)==D('0.98657311'),'bias')
    check(all(abs(D(t['gray'])-D(t['Stotal']))<D('8.7e-7') and abs(D(t['gray'])-D(t['Ytotal']))>D('9.5e-5') for t in a[11:]),'totals')
    for j,t in enumerate(csv.DictReader(open('zhang.csv'))):
        check(D(t['Y_inf'])<D('.000044') and (not j or D(t['S_inf'])>D('.00016')),'S34')
    z=g['0'];check(abs(lit.number(z,'Y_total')-complex(.153122626963,-.010443911002))<1.4e-12,'S19')
    for k,target in [('dir',.861400+.347958j),('mix',.096965+.056497j)]:
        u=lit.number(z,'Y_'+k)/lit.number(z,'w')**2-target
        check(max(abs(u.real),abs(u.imag))<5e-7,'Bourg')
    print('PASS Khera v3 Figs. 1/3 and Tables II/III, 6 Zhang S34 spins plus S19, both Bourg channels')
def near():
    T={r['k']:r for r in rows('records/leading/1.jsonl')}
    check(list(T)==list(range(4,13))+[16,20,24,28,32],'leading')
    for r in rows('leading_balls.jsonl'):check(r==T[r['k']],'old leading')
    P=rows('records/confinement/parent.jsonl')
    check([d['k'] for d in P]==list(T),'confinement')
    for d in P:
        k=d['k'];b=(D(10)**(-k)*(2-D(10)**(-k))).sqrt()
        for name,v in T[k].items():
            if name=='k':continue
            check(len(v)==4 and all(box(x)<=2 for x in v),'matched width')
            x,y,m=[center(z,30) for z in v[:3]]
            check(abs((x*x+y*y).sqrt()-m)<D('5e-30'),'leading norm')
        p=[center(z,20) for z in d['P']]
        check(all(box(z)<=2 for z in d['P']) and 0<=d['gain']<.5,'bilateral root')
        err=sum((x-center(y,30))**2 for x,y in zip(p,T[k]['Pstar'][:2])).sqrt()
        check(abs(err-center(d['error'],20))<D('5e-20') and err<2*b,'Pstar')
        check(D('4.85e-6')<center(d['shift'],20)<D('4.90e-6'),'shift')
        if k>=12:check(err<D('4.8e-6'),'resolved')
    out,models,delta,shift=diag.fits()
    check(Path('fits.csv').read_text()==out and models[0][2]<3.31e-7 and models[1][2]>5e-6,'detuning fit')
    for r in csv.DictReader(io.StringIO(out)):
        check(abs(complex(float(r['free_scale_re']),float(r['free_scale_im']))-(1.012-.014j))<.0012,'multiplier')
        check(float(r['fixed_rms'])*25<float(r['raw_rms']),'rms')
    check(len(pr.records('charts'))==19 and diag.charts()==Path('high_spin.csv').read_text(),'refinement')
    print('PASS 14 isolated bilateral parent boxes and matched terms, four complex regressions and 19 two-chart refinements')
def finite():
    F=pr.records('finite');C=pr.records('charts')
    T={r['k']:r for r in rows('records/leading/1.jsonl')}
    check(set(F)=={f'{k}-96-19-48' for k in range(4,13)},'finite systems')
    for key,v in F.items():
        check(v['n']==96 and v['na']==19 and v['q']==48 and v['panels']<=10,'settings')
        for name in diag.columns+['w']:
            for t,z in zip(v[name],C[key][name]):
                check(box(t)<=2 and D(t[0])<=D(z)*10**25<=D(t[1]),'finite row',key,name)
        k=v['k']
        b=(D(10)**(-k)*(2-D(10)**(-k))).sqrt()
        loss=sum((abs(2*(int(i==0)-center(pair,25))/b-center(T[k]['Pstar'][i],30))+D('3e-25')/b)**2 for i,pair in enumerate(v['w']))
        check(loss<4*b*b,'finite detuning')
        for name,offset in [('Y_total',['.1034','-.00506']),('S_total',['.10526','-.00498'])]:
            k=v['k']
            bound=sum((abs(center(x,25)-D(o)-center(y,30))+D('2e-25'))**2 for x,o,y in zip(v[name],offset,T[k][name]))
            check(bound<4*D(10)**(-k)*(2-D(10)**(-k)),'finite K',k)
    print('PASS 9 finite collocation enclosures and K=2 for both totals on this discrete model only')
def decimal_cosines():
    # Independent lightweight DCT check, 75-place decimal arithmetic.
    def atan_inv(b):
        z=D(1)/b
        return sum((-1)**k*z**(2*k+1)/(2*k+1) for k in range(65))
    pi=16*atan_inv(5)-4*atan_inv(239)
    v=[]
    for i in range(34):
        x=i*pi/33
        u=w=D(1)
        for k in range(1,55):
            w=-w*x*x/((2*k-1)*2*k)
            u+=w
        v.append(u)
    return v+v[-2:0:-1]
def fits():
    d=pr.records('proof')['dct'];coeff=d['coeff']
    check(len(d['links'])==61 and all(0<=j<100 for j in d['links']),'links')
    N=pr.nodes();v=decimal_cosines()
    for j in range(1,33):
        a=((1+v[j])*D(1999).ln()/2).exp()
        spin=D(N[j]['spin'].split('+')[0][1:])
        check(abs((a-1)/(a+1)-spin)<D('1e-68'),'Lobatto abscissa',j)
    check(set(coeff)=={b+'_'+s for b in ['Y','S','S5','S6'] for s in ['dir','mix','total']},'coeff labels')
    for key,pair in coeff.items():
        check(len(pair)==2,'coordinates')
        check(sum(abs(t) for c in pair for t in c)<bn.unit//5,'uniform polynomial norm',key)
        for s,c in enumerate(pair):
            check(len(c)==34 and sum(map(abs,c))<bn.unit,'polynomial bound')
            vec=[center(N[j][key][s])/(2 if j in [0,33] else 1) for j in range(34)]
            for k,t in enumerate(c):
                z=sum(y*v[(j*k)%66] for j,y in enumerate(vec))*(1 if k in [0,33] else 2)/33
                check(type(t)==int and abs(z*bn.unit-t)<D('.51'),'DCT replay',key,k)
    for name in ['plain','robust']:
        check(bn.analyze(coeff,name=='robust')==d[name],'Bernstein signs',name)
    check(d['residual'].keys()==coeff.keys() and max(d['residual'].values())==737636685,'holdouts')
    print('PASS 34 Lobatto nodes, 61 prograde links, 816 DCT coefficients, exact Bernstein signs for the fits and conditional test')
def targets():
    v=pr.records('targets')
    links=pr.records('links')['check']
    check(len(v)==32 and v.keys()==links.keys() and set(v).isdisjoint(pr.grid()),'target set')
    cells=list(csv.reader(open('line/path0.csv')))
    for a,d in v.items():
        point(d)
        p=links[a]
        l,r=map(int,cells[p['index']][:2])
        check(d['spin']==a and l<D(a)*10**10<r and 0<p['ratio_ppm']<=10**6,'target link',a)
        check(len(p['residual'])==12 and max(p['residual'].values())<10**9,'residual',a)
    check(witnesses.table()==Path('witnesses.csv').read_text(),'target export')
    print('PASS 32 additional linked point enclosures, 8 interior extrema and 4 imaginary crossings by strict comparisons, existence only')
def residuals():
    # Independent center-value replay by forward recurrence rather than Clenshaw.
    d=pr.records('proof')['dct']
    links=pr.records('links')['check']
    grid={v['spin']:v for v in rows('spins.jsonl') if D(v['spin'])>=0}
    grid.update(pr.grid())
    new=pr.records('targets')
    check(len(grid)==68 and set(new).isdisjoint(grid),'residual grids')
    peaks=dict.fromkeys(d['coeff'],D(0));samples=dict.fromkeys(d['coeff'],0)
    for a,v in {**grid,**new}.items():
        t=D(a)
        x=2*((1+t)/(1-t)).ln()/D(1999).ln()-1
        z=[D(1),x]
        for i in range(2,34):z.append(2*x*z[-1]-z[-2])
        for name,c in d['coeff'].items():
            if name not in v:continue
            samples[name]+=1
            delta=[sum(b*h for b,h in zip(row,z))/bn.unit-center(v[name][j]) for j,row in enumerate(c)]
            err=sum(u*u for u in delta).sqrt()*10**22
            if a in new:
                hi=links[a]['residual'][name]
                check(hi-1-D('1e-10')<err<=hi,'target check',name,a)
            else:peaks[name]=max(peaks[name],err)
    for name,e in peaks.items():
        hi=d['residual'][name]
        check(hi-1-D('1e-10')<e<=hi and hi<=737636685,'grid check',name)
        check(samples[name]==(61 if name.startswith(('S5','S6')) else 100),'count',name)
    check(witnesses.errors()==Path('fit_errors.csv').read_text(),'residual export')
    print('PASS 966 comparison values, decimal replay of 12 grid maxima and 384 additional pointwise error bounds')

def recalculate():
    import calibration
    calibration.run()
    def fresh(file):
        return subprocess.check_output([sys.executable,'-B',file+'.py']).decode()
    for name,file in [('proof','dct'),('links','check')]:
        given=json.loads(Path('records',name,file+'.jsonl').read_text())
        result=json.loads(fresh(name))
        if name=='proof':
            # Link order follows directory iteration. Preserve every multiplicity.
            for obj in [given,result]:obj['links'].sort()
        check(result==given,'fresh coefficients, signs or membership',name)
    print('PASS recomputed Arb transform, links, maxima and polynomial signs')
    for test in ['match','throat']:
        print(fresh(test).strip())
    P=rows('records/confinement/parent.jsonl')
    recomputed=list(map(json.loads,fresh('confinement').splitlines()))
    for a,b in zip(recomputed,P,strict=True):
        x,y=a.pop('gain'),b.pop('gain')
        # The proof in solve() compares balls before conversion to float.
        check(a==b and 0<=x<.5 and 0<=y<.5,'confinement',a,b,x,y)
    print('PASS 14 new confinement tests and exact integer endpoints',flush=True)

def verify():
    sources();evidence();points();tubes();literature();near();finite();fits();targets();residuals()
    for path,s in pr.make().items():
        check(Path(path).read_text()==s,'export',path)
    print('PASS exported projections, coefficients and brackets',flush=True)
    recalculate()
    subprocess.run([sys.executable,'-B','independent/compare.py'],check=True)
    print('PASS offline replay. These checks do not regenerate the archived point and chart solves.')
if __name__=='__main__':
    check(__debug__ and sys.argv[1:]==[],'unoptimized Python, no arguments')
    inventory()
    verify()
