"""Read-only, offline verification with the Python standard library."""
if not __debug__: raise SystemExit("Use unoptimized Python")
import csv, io, hashlib, math, os, re, subprocess, sys
from pathlib import Path
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
os.chdir(root)
sys.path.insert(0,str(root))
from diagnostics import check, catalog, trace, field, diagnostics, D
from identities import identities

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def inventory():
    files=[]
    for p in sorted(root.rglob('*')):
        check(not p.is_symlink(),'link '+str(p))
        if p.is_file() and p!=root/'SHA256SUMS':
            files.append(f'{sha(p)}  {p.relative_to(root).as_posix()}\n')
    check(''.join(files).encode()==Path('SHA256SUMS').read_bytes(),'code inventory')
    print('PASS code SHA256SUMS',len(files),'files')

def evidence():
    log=Path('replay.log').read_text()
    check(log.startswith('personal jannik-21093 ') and log.count('REJECT ')==4,'personal replay')
    sections=log.split('BEGIN ')[1:]
    names=['release','sanitize','mutations','independent','grid0','grid1','grid2']
    check([s.splitlines()[0] for s in sections]==names,'jobs')
    for section,job in zip(sections,names):
        check(section.strip().endswith('PASS '+job),job)
        inputs=set()
        outputs=set()
        for row in section.splitlines():
            if row.startswith(('input ','output ')):
                kind,digest,name=row.split()
                (inputs if kind=='input' else outputs).add(name)
                path='traces/'+name if name.startswith('grid') else name
                check(sha(path)==digest,'replay digest '+path)
        native={'aretakis_r2_cert.cpp','aretakis_r2_raw.py','include/grproof/arb_core.hpp','diagnostics.py'}
        if job in ('release','sanitize'):
            check(outputs=={'connection.py','symbolic.log','cert.txt','witness.txt','catalog.csv'},'outputs')
            check(('-fsanitize=address,undefined' if job=='sanitize' else '-O2') in section,'flags')
        elif job=='mutations':
            native.add('witness.txt')
            check(all(k in section for k in ['left inertia','right inertia','ArithmeticError: rho','ArithmeticError: ratio']),'negative tests')
        elif job=='independent':
            native={'independent.py','cert.txt','witness.txt'}
            check(all(k in section for k in ['B 315 numbers','D 50 numbers','W 810 numbers','PASS independent 25 roots 90 W 105 B 25 D']),'polar ODE')
        else:
            native={'evolution.py','connection.py'}
            check(outputs=={job+'.csv'},'grid output')
        check(inputs==native|{'remote_job.py'},'input set '+job)
    print('PASS replay digests for release, sanitizer, four rejections, polar ODE and three grids')

def proof():
    c=catalog()
    check(c.encode()==Path('catalog.csv').read_bytes(),'diagonal export')
    rows=list(csv.DictReader(io.StringIO(c)))
    positive=[a for a in rows if int(a['m'])]
    check(len(positive)==20 and sum(D(a['B'])>0 for a in positive)==12,'signed counts')
    check(all(0<D(a['abs_B_over_abs_axis'])<1 for a in positive),'relative bound')
    check(sum(a['weight']=='principal' for a in positive)==7,'weights')
    check([(a['ell'],a['m']) for a in positive if (a['weight']=='principal')!=bool(int(a['above_asymptotic_ratio']))]==[('4','3')],'exception')
    for branch in ['principal','supplementary']:
        check({D(a['B'])>0 for a in positive if a['weight']==branch}=={True,False},branch)
    records=Path('cert.txt').read_text().splitlines()
    subset=Path('subset.txt').read_text().splitlines()
    check(len(set(subset))==74 and set(subset)<=set(records),'lower-degree comparison')
    check(sum(len(s.split())-(3 if s.startswith('D') else 4) for s in records)==1175,'real fields')
    raw=Path('symbolic.log').read_bytes()
    check(b''.join(s[3:] for s in raw.splitlines(True) if s.startswith(b'py '))==Path('connection.py').read_bytes(),'connection')
    for marker in ('spin -2 PASS','spin 2 PASS','-51*sqrt(15)/35','compensated charge PASS','IRG frame variation PASS','Codazzi, polarization, integration by parts and spherical controls PASS'):
        check(marker.encode() in raw,marker)
    print('PASS 25 roots, 90 signed modes, 105/105 nonzero B, 20/20 nonzero positive-order diagonals, 1175 values at 50 places')
    print('PASS 74 subset records, 7 principal, 13 supplementary, sole exception (4,3), symbolic transcript and generated lift')

def histories():
    runs=[]
    for host in ('hostA','hostB','grid'):
        results=[]
        for i,(n,top,rate,rad,na) in enumerate([(152,7,16,120,28),(176,8,20,150,34),(200,9,24,180,40)]):
            rows=trace(host,i)
            check(len(rows)==5*rate+1 and len(rows[0])==29,'shape')
            for j,r in enumerate(rows):
                check(all(map(math.isfinite,r.values())),'finite')
                check([r[k] for k in ('level','n','top','rate','rad','angles','v')]==[i,n,top,rate,rad,na,2*j/rate],'grid')
            r=rows[0]
            check(r['F2']==r['Fr2']==field(r,'H')==field(r,'I')==0,'zero initial data')
            check(r['shear']<1e-8 and r['psi0']<1e-7 and r['F1']<1e-5,'support')
            check(max(s['psi0'] for s in rows)>.02 and max(s['shear'] for s in rows)>.01,'radiation')
            d=diagnostics(rows)
            check(min(abs(d['H']),abs(d['comp']),d['focus'])>.001,'response')
            check(d['balance']<2.43e-11 and d['decimated']<7.31e-8 and d['shearGap']<1e-10,'balance')
            check(d['maxRatio']<.042 and d['maxGap']<1.e-5,'derivatives')
            results.append(d)
            print(host,i,' '.join(f'{k}={v:.10g}' for k,v in d.items()))
        for key in ('H','comp','curvature','bulk','bianchi'):
            a,b,c=[d[key] for d in results]
            if key in ('H','comp'): check(abs(c-b)<min(abs(b-a),.01*abs(c)),key)
            else: check(c<b<a and c<.01,key)
        runs.append(results)
    for a,b in zip(*runs[:2]):
        for key in ('H','comp','area','focus'):
            check(abs(a[key]-b[key])<.0001*abs(a[key]),'original host tolerance')
    check(sha('traces/hostA2.csv')==sha('traces/hostB2.csv'),'original fine agreement')
    a,b=runs[0][2],runs[2][2]
    shift=abs(a['comp']-b['comp'])/abs(a['comp'])
    check(.0002388<shift<.000239 and abs(a['directGap']-5.599236398e-7)<1e-15,'repeat variation')
    check(a['directGap']>runs[0][1]['directGap'],'frame sensitivity')
    print(f'PASS nine histories, original pair <0.01%, repeat relative change {100*shift:.8f}% (exceeds 0.01%)')
def refusals():
    for path in sorted(root.glob('*.py')):
        compile(path.read_bytes(),path.name,'exec')
        if path.name=='connection.py': continue  # Generated library without a command line.
        for mode in ('-O','-OO'):
            p=subprocess.run([sys.executable,'-B',mode,path.name],capture_output=True)
            check(p.returncode==1 and p.stderr.strip()==b'Use unoptimized Python' and not p.stdout,(path,mode))
    print('PASS -O and -OO refused by all Python entry points')

if __name__=='__main__':
    check(len(sys.argv)==1,'Usage: python3 -B verify.py')
    inventory()
    evidence()
    identities()
    proof()
    histories()
    refusals()
    inventory()
    print('PASS standalone offline verification')
