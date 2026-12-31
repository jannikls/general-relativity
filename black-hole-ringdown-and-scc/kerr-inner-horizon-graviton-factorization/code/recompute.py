"""Rebuild one complete numerical replica in a temporary tree. Supply an empty output directory."""
import os,subprocess,tempfile,shutil,sys,re
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
if len(sys.argv)!=3 or sys.argv[1] not in ('arm64','x86a','x86b'):
    sys.exit('Usage: python3 -B recompute.py arm64|x86a|x86b OUTPUT')
replica=sys.argv[1]
output=Path(sys.argv[2]).resolve()
if output==root or root in output.parents:sys.exit('Use a directory outside the supplement.')
output.mkdir(exist_ok=True,parents=True)
assert not list(output.iterdir())
for group,jobs in [('geometry','master lum kerr latitude grid'),('polar','modes low tail pv')]:
    with tempfile.TemporaryDirectory(dir=output) as t:
        d=Path(t)/group
        shutil.copytree(root/group,d)
        env=dict(os.environ,TMPDIR=t,OMP_NUM_THREADS='1',UBSAN_OPTIONS='halt_on_error=1',
            ASAN_OPTIONS='detect_leaks=0:halt_on_error=1:quarantine_size_mb='+('16' if group=='geometry' else '12'))
        for job in jobs.split():
            path=d/'logs'/f'{job}-{replica}.log'
            with path.open('w') as f:
                for cfg in ['rel','san']:
                    item='src/'+job+'.cpp' if group=='geometry' else job
                    subprocess.run(['bash','src/build.sh',item,cfg,'solver'],cwd=d,env=env,check=True)
                    for bits in ['256','512']:
                        tag=' '.join(([job] if group=='polar' else [])+[cfg,bits])
                        print(group,job,tag,flush=True)
                        print('BEGIN',tag,file=f)
                        def solve(*args,code=0):
                            p=subprocess.run(['./solver',bits,*args],text=True,cwd=d,env=env,capture_output=True)
                            if p.returncode!=code or p.stderr:
                                raise RuntimeError((job,cfg,bits,args,p.returncode,p.stderr))
                            f.write(p.stdout)
                        if job!='low':solve()
                        if job=='kerr':
                            for k in ('2','3','4'):solve(k,code=65)
                        if job in ('kerr','low'):
                            for row in (d/'data/bands.txt').read_text().splitlines():
                                solve(*row.split())
                        print('PASS',tag,file=f,flush=True)
            shutil.copyfile(path,output/path.name)
        subprocess.run([sys.executable,'-B','verify.py'],cwd=d,check=True)
print('Both numerical suites passed with one newly built replica.')

