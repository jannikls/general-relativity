"""Run the high carrier, extended or suppressed-force experiment in a disposable copy."""
from pathlib import Path
import tempfile,subprocess,sys
def variant(src,case):
    files=dict(src)
    # Keep the exponential estimator entirely separate from the solver.
    def sub(file,a,b):
        assert files[file].count(a)==1
        files[file]=files[file].replace(a,b)
    sub('run.py',b'for n in [16,24,32]:',b'for n in [32]:')
    sub('run.py',b'yield w,n,14,1,3,[2,1,.5],1',b'yield w,n,5,1,5,[1],1')
    sub('run.py',b"'3200'",b"'8000'")
    sub('run.py',b"b'3200,'",b"b'8000,'")
    sub('run.py',b'==402',b'==1002')
    sub('setup_star.py',b'1,2700',b'1,5400')
    sub('setup_star.py',b'r<2400',b'r<4800')
    if case=='free':
        sub('evolve.cpp',b'st.push_back({G[i-lo]',b'su=cv=tv=0; st.push_back({G[i-lo]')
    return files

if __name__=='__main__':
    case=sys.argv[1]
    assert case in ('high','long','free')
    files={k:Path(k).read_bytes() for k in ('run.py','star.py','setup_star.py','evolve.cpp')}
    if case=='high':
        files['run.py']=files['run.py'].replace(b'[16,24,32]',b'[64,128,256]').replace(b'yield w,n,14,1,3,[2,1,.5]',b'yield w,n,90,1,3,[2,1,.5]').replace(b'[0,10,1,3,30]',b'[0]')
    else:
        files=variant(files,case)
        files['run.py']=files['run.py'].replace(b'[0,10,1,3,30]',b'[10,30]' if case=='long' else b'[10]')
    out=Path(case)
    out.mkdir(exist_ok=True)
    for k,data in files.items():(out/k).write_bytes(data)
    for build in ['release','san']:subprocess.run([sys.executable,'-B','run.py',build],cwd=out,check=True)
