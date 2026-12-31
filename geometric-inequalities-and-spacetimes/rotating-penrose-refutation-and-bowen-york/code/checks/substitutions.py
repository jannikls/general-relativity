"""Public negative controls for exact coefficient identity and trailing records."""
from pathlib import Path
import tempfile,resource,subprocess,shutil,sys
if not __debug__: raise RuntimeError("Enable assertions")
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
root=Path.cwd()
with tempfile.TemporaryDirectory(dir=root) as wd:
    w=Path(wd)
    shutil.copytree(root/'inputs',w/'inputs')
    p=w/'inputs/bern.in'
    data=p.read_bytes()
    altered=data.replace(b'8800185000619512500000',b'8800185000619512500001',1)
    assert altered!=data
    p.write_bytes(altered)
    s=subprocess.run([sys.executable,'-B',str(root/'src/bounds.py'),'--check'],cwd=w,text=True,capture_output=True,timeout=120)
    assert s.returncode==1 and 'Bernstein coefficient mismatch' in s.stderr and p.read_bytes()==altered
    print('REJECT coefficient increased by one, degree and interval unchanged')
    p.write_bytes(data)
    for name in ('rt21','bern','extreme','j286.51970','wave1'):
        f=w/'inputs'/(name+'.in')
        a=f.read_bytes()
        f.write_bytes(a+b'\n17\n')
        s=subprocess.run([str(root/'verify'),'256','3']+([] if name=='wave1' else ['300']),cwd=w,text=True,capture_output=True,timeout=300)
        assert s.returncode and 'unexpected input tail' in s.stderr and 'PASS' not in s.stdout
        print('REJECT trailing record',name)
        f.write_bytes(a)
