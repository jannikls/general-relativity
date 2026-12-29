"""Remote-only release, sanitizer, independent ball and symbolic reproduction."""
if not __debug__: raise SystemExit("Unoptimized Python required")
import sys, os, json
sys.dont_write_bytecode=True
from pathlib import Path
from personal import check, digest, jobs
ROOT=Path(__file__).resolve().parent
SOURCES=('scatter.cpp','include/grproof/arb_core.hpp','vacuum.cpp','diagnostics.hpp','rhs.hpp',
         'identities.py','geometry_check.py','derive.py','grproof/__init__.py','grproof/verify_kit.py','cells.py')
FLAGS=['-std=c++20','-ffp-contract=off','-pthread','-Iinclude']
BUILDS=[['-O2'],['-O1','-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all','-fno-omit-frame-pointer','-no-pie']]
TASKS=('scatter','evolve','tidal')

def main():
    if len(sys.argv)!=2: raise SystemExit("Supply an empty output directory outside this distribution")
    dst=Path(sys.argv[1]).resolve()
    if dst.is_relative_to(ROOT): raise SystemExit('Specify an external output directory')
    check()
    import modal
    dst.mkdir(parents=True,exist_ok=True)
    if any(dst.iterdir()):raise SystemExit('Output directory must be empty')
    inputs={k:(ROOT/k).read_bytes() for k in SOURCES}
    flags,builds=FLAGS,BUILDS
    app=modal.App('kerr-connection-reproduction')
    image=(modal.Image.from_registry('ubuntu:24.04',add_python='3.12')
          .apt_install('build-essential','g++','libflint-dev','libgmp-dev','libmpfr-dev')
          .pip_install('sympy==1.14.0','python-flint==0.9.0'))

    @app.function(image=image,cpu=2,memory=6144,timeout=3000,max_containers=16,serialized=True,include_source=False)
    def worker(payload,source,batch):
        import subprocess,os,tempfile,platform,sys
        from pathlib import Path
        os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1",
                          ASAN_OPTIONS="halt_on_error=1:detect_leaks=1",UBSAN_OPTIONS="halt_on_error=1")
        with tempfile.TemporaryDirectory() as work:
            for k,v in payload.items():
                dest=Path(work)/k
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(v)
            def run(args):
                r=subprocess.run(args,cwd=work,capture_output=True,timeout=1900)
                if r.returncode or r.stderr:raise RuntimeError((args,r.returncode,r.stderr[-2500:]))
                return r.stdout
            version=[platform.machine(),run(['g++','-dumpfullversion']).decode().strip(),
                     run(['dpkg-query','-W','-f=${Version}','libflint-dev']).decode()]
            if source=='python':
                return version,[run([sys.executable,'-B',k]) for k in batch]
            libs=['-lflint','-lgmp','-lmpfr'] if source=='scatter.cpp' else []
            results=[]
            for opts in builds:
                run(['g++',*flags,*opts,source,'-o','program',*libs])
                results.append([run(['./program',*args.split()]) for _,_,args in batch])
            if results[0]!=results[1]:raise ValueError('release and sanitizer disagree')
            return version,[(task,i,x,y) for (task,i,_),x,y in zip(batch,*results,strict=True)]
    rec={'workspace':'jannik-21093','profile':'personal','flags':flags,'builds':builds,
         'sources':{k:digest(v) for k,v in inputs.items()},'pairs':{},'files':{}}
    with modal.enable_output(),app.run():
        rec['app']=app.app_id
        print('APP',app.app_id,flush=True)
        py=worker.spawn(inputs,'python',['identities.py','geometry_check.py','derive.py','cells.py'])
        batches=[]
        for src,parts in [('scatter.cpp',12),('vacuum.cpp',13)]:
            seq=[(task,i,args) for task in TASKS if jobs(task)[0]==src for i,args in enumerate(jobs(task)[1])]
            batches.extend((inputs,src,seq[i::parts]) for i in range(parts))
        blocks={}
        for ver,items in worker.starmap(batches,order_outputs=False):
            for task,i,x,y in items:
                k=f'{task}/{i}'
                if k in blocks or x!=y or not x:raise ValueError(k)
                blocks[k]=x
                rec['pairs'][k]=[jobs(task)[1][i],len(x),digest(x),digest(y)]
            print('PAIRS',len(blocks),ver,flush=True)
        for task in TASKS:
            _,args,name=jobs(task)
            data=b''.join(blocks[f'{task}/{i}'] for i in range(len(args)))
            if data!=(ROOT/name).read_bytes():raise ValueError(name)
            rec['files'][name]=digest(data)
            print('EXACT',name,len(data),digest(data),flush=True)
        version,(raw,geo,head,cells)=py.get()
        rec['platform']=version
        if head!=inputs['rhs.hpp'] or raw+geo!=(ROOT/'symbolic.log').read_bytes():raise ValueError('symbolic')
        print('EXACT symbolic results and rhs.hpp',digest(head))
        from decimal import Decimal
        bounds={(a,b):[Decimal(c),Decimal(d)] for a,b,c,d in (ln.split()[1:] for ln in
            (ROOT/'scattering.txt').read_text().splitlines() if ln.startswith('CELL '))}
        for row in cells.decode().splitlines():
            i,m,x,y=row.split()
            if not all(u>v for u,v in zip(map(Decimal,(x,y)),bounds.pop((i,m)))):raise ValueError(row)
        if bounds:raise ValueError(bounds)
        print('PASS 186 independent compact bounds')
        (dst/'cells.txt').write_bytes(cells)
        rec['files'].update({'cells.txt':digest(cells),'symbolic.log':digest(raw+geo)})
        (dst/'replay.json').write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
        print('PASS 177 pairs',flush=True)
if __name__=='__main__': main()
