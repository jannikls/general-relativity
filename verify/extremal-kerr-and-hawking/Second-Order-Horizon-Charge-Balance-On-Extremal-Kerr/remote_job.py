"""Ephemeral Modal worker. Its cwd contains only selected unsealed inputs."""
if not __debug__: raise SystemExit("Use unoptimized Python")
import os, sys, platform, subprocess, hashlib
from pathlib import Path as P
if not os.environ.get('MODAL_TASK_ID') or os.environ.get('MODAL_PROFILE')!='personal':
    raise SystemExit('personal Modal worker required')
def run(cmd,inp=None,env=None,fail=None):
    r=subprocess.run(cmd.split(),input=inp,capture_output=True,env=env)
    if fail:
        if r.returncode!=1 or fail not in r.stderr.decode(): raise RuntimeError((cmd,r.returncode,r.stderr[-600:]))
        print('REJECT',cmd,fail,r.returncode,r.stderr.decode().strip().splitlines()[-1])
    elif r.returncode or r.stderr:
        raise RuntimeError((cmd,r.returncode,r.stderr[-1500:]))
    return r.stdout
sha=lambda v:hashlib.sha256(v).hexdigest()
kind=sys.argv[1]
print(kind,platform.machine(),sys.version.split()[0],run('g++ -dumpfullversion').decode().strip(),
      run('dpkg-query -W libflint-dev').decode().strip(),os.environ['MODAL_TASK_ID'])
if kind.startswith('grid'):
    import numpy,scipy
    print('numpy',numpy.__version__,'scipy',scipy.__version__)
    P(kind+'.csv').write_bytes(run('python3 -B evolution.py '+kind[-1]))
elif kind in ('release','sanitize','mutations'):
    import sympy,flint
    print('sympy',sympy.__version__,'flint',flint.__version__)
    src='aretakis_r2_cert.cpp'
    raw='aretakis_r2_raw.py'
    opts='-O2' if kind!='sanitize' else '-O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -ftrapv -no-pie'
    def build(binary,extra='',source=src):
        cmd=f'g++ -std=c++20 -pthread -Iinclude {opts} {extra} {source} -o {binary} -lflint -lmpfr -lgmp'
        print(cmd)
        run(cmd)
    build('fixed')
    if kind=='mutations':
        wit=P('witness.txt').read_bytes()
        def mutate(name,dest,old,new):
            t=P(name).read_text()
            if t.count(old)!=1: raise ValueError(old)
            P(dest).write_text(t.replace(old,new))
            print(name,old,'=>',new)
        mutate(src,'schur.cpp','penalize?sq(norm)/gap','penalize?gap')
        build('bad',source='schur.cpp')
        run('./bad',wit,fail='left inertia')
        run('./fixed',wit.replace(b'2 2 2.543',b'2 2 -2.543'),fail='right inertia')
        mutate(raw,'balance.py','w-2*y**2/(3*K)','w-y**2/(3*K)')
        run('python3 -B balance.py',fail='ArithmeticError')
        base=run('./fixed',wit)
        P('cert.txt').write_bytes(base)
        run('python3 -B diagnostics.py')
        lines=base.decode().splitlines()
        i=next(i for i,s in enumerate(lines) if s.startswith('B 2 2 2 -'))
        lines[i]=lines[i].replace(' -',' ',1)
        P('cert.txt').write_text('\n'.join(lines)+'\n')
        print('flipped B 2 2 2 sign')
        run('python3 -B diagnostics.py',fail='ArithmeticError: ratio')
    else:
        build('search','-DSEARCH')
        w=b''.join(run('./search '+str(m)) for m in range(7))
        P('witness.txt').write_bytes(w)
        P('cert.txt').write_bytes(run('./fixed',w))
        env=dict(os.environ)
        if kind=='sanitize':
            # Stock CPython + ASan interceptors. Native compile flags apply to C++ only.
            pre=':'.join(run('g++ -print-file-name='+v).decode().strip() for v in ['libasan.so','libubsan.so'])
            env.update(LD_PRELOAD=pre,PYTHONMALLOC='malloc',ASAN_OPTIONS='detect_leaks=0:halt_on_error=1')
            print('stock Python LD_PRELOAD',pre,'PYTHONMALLOC=malloc',env['ASAN_OPTIONS'])
        log=run('python3 -B '+raw,env=env)
        P('symbolic.log').write_bytes(log)
        P('connection.py').write_bytes(b''.join(x[3:] for x in log.splitlines(True) if x.startswith(b'py ')))
        run('python3 -B diagnostics.py')
elif kind=='independent':
    print(run('python3 -B independent.py').decode())
else: raise ValueError(kind)
