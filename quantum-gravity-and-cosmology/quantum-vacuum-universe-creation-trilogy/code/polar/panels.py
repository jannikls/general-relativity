"""One ARM replay and one x86 replay of every panel, both build modes."""
import concurrent.futures as cf
import subprocess as sp
import hashlib,sys,platform,os
from pathlib import Path
CENTER='0.8619698595247867'
START=[16,16,16,27,34,38,41,44,44,47,47,49,49,51,51,51,51]
LIMIT={'x86a':4,'x86b':2,'arm':4}
def keys(host):
    full=[(l,j) for l,i in enumerate(START) for j in range(i,97)]
    return [k for i,k in enumerate(full) if host=='arm' or (host=='x86b')==(i%3==0)]
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def panel(k):
    l,j=k
    arg=f'{CENTER} {l} {j} 1'
    pair=[]
    for mode in ('release','checked'):
        r=sp.run(['./sample-'+mode,arg],stdout=sp.PIPE,stderr=sp.PIPE)
        if r.returncode or r.stderr or not r.stdout:
            raise RuntimeError([mode,arg,r.returncode,r.stderr])
        pair.append(r.stdout)
    if pair[0]!=pair[1]:
        raise RuntimeError(arg)
    return pair[0].decode('ascii').strip()
def header(host,src,binary,n):
    print('HOST',host,platform.machine(),n,flush=True)
    for p in (src+'.cpp','build.sh','env.sh','include/grproof/arb_core.hpp','include/grproof/v5/validated_kernel.hpp',binary+'-release',binary+'-checked'):
        print('SHA',p,digest(p),flush=True)
    print('COMPILER',sp.check_output(['clang++','--version']).decode().splitlines()[0],flush=True)
    print('PAIRED',flush=True)
if __name__=='__main__':
    host=sys.argv[1]
    pool=LIMIT[host]
    header(host,'sample','sample',pool)
    todo=keys(host)
    skip={tuple(map(int,line.split()[1:3])) for line in Path('skip.log').read_text().splitlines() if line.startswith(CENTER+' ')}
    todo=[k for k in todo if k not in skip]
    fails=0
    with cf.ThreadPoolExecutor(max_workers=pool) as ex:
        for fut in cf.as_completed([ex.submit(panel,k) for k in todo]):
            try:
                print(fut.result(),flush=True)
            except Exception as exc:
                print('REJECT',str(exc),file=sys.stderr,flush=True)
                fails+=1
    if fails:
        sys.exit(1)
    print('PASS',len(todo))
