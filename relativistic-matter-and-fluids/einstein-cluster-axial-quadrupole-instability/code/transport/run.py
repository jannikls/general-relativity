"""One thread per process. Each dataset reuses identical equilibrium and orbit data."""
import os
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',ASAN_OPTIONS='halt_on_error=1',UBSAN_OPTIONS='halt_on_error=1:print_stacktrace=1')
from pathlib import Path
import tempfile,hashlib,subprocess,datetime,platform,json,sys
from setup_star import build
root=Path(__file__).resolve().parent
def sha(data): return hashlib.sha256(data).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def jobs(extra):
    for w in [0,10,1,3,30]:
        if not extra:
            for n in [16,24,32]:
                yield w,n,14,1,3,[2,1,.5],1
        else:
            yield w,48,14,1,3,[1],1
            if w==0:
                for n in [64,128,256]: yield w,n,90,1,3,[1,.5],1
            else:
                yield w,24,14,2,4,[1],1
                yield w,32,5,1,3,[1],1
                if w==10: yield w,64,14,1,3,[1],1
def run(kind,only=None):
    san=kind=='san'
    out=root/'data'/kind
    out.mkdir(parents=True,exist_ok=True)
    compiler=os.environ.get('CXX','clang++')
    flags=['-std=c++20','-ffp-contract=off','-Wall','-Wextra','-Werror']
    flags+=['-O2','-fsanitize=address,undefined','-fno-sanitize-recover=all','-fno-omit-frame-pointer'] if san else ['-O3','-DNDEBUG']
    with tempfile.TemporaryDirectory() as work:
        def cmd(args):
            proc=subprocess.run(args,cwd=work,capture_output=True)
            if proc.returncode or proc.stderr:
                raise RuntimeError((args,proc.returncode,proc.stderr[-2400:]))
            return proc.stdout
        info=dict(time=now(),machine=platform.machine(),compiler=cmd([compiler,'--version']).decode().splitlines()[0],flags=flags,
                  files={f:sha((root/f).read_bytes()) for f in ('evolve.cpp','star.py','setup_star.py','run.py')})
        cmd([compiler,*flags,str(root/'evolve.cpp'),'-o','solver'])
        fn=Path(work)/'input'
        for w,n,c,ref,density,steps,outer in jobs(kind=='extra'):
            label=f'w{w}_n{n}_c{c}_q{ref}'
            if only and label!=only:continue
            rec=dict(info,started=now(),background=build(w/1000,n,fn,c,ref,density,outer),input=sha(fn.read_bytes()),runs={})
            for dt in steps:
                path=out/f'{label}_dt{dt}.csv'
                data=cmd(['./solver','input',str(dt),'3200'])
                assert len(data.splitlines())==402 and data.splitlines()[-1].startswith(b'3200,')
                if san and (root/'data/release'/path.name).exists():assert (root/'data/release'/path.name).read_bytes()==data
                path.write_bytes(data)
                rec['runs'][path.name]=sha(data)
                print(now(),kind,path.name,data.splitlines()[-1].decode()[:44],flush=True)
            rec['finished']=now()
            (out/(label+'.json')).write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':run(*sys.argv[1:])
