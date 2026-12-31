"""Perturb untrusted candidate numbers in isolated copies and require a hard failure."""
from pathlib import Path
import tempfile,subprocess,shutil,resource
root=Path.cwd()
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
for name in ['rt21','extreme','j286.51970','wave1']:
    with tempfile.TemporaryDirectory(dir=root) as wd:
        tmp=Path(wd)
        shutil.copytree(root/'inputs',tmp/'inputs')
        target=tmp/'inputs'/(name+'.in')
        head,body=target.read_text().split('\n',1)
        vals=body.split()
        vals[0]=str(float(vals[0])+0.001)
        target.write_text(head+'\n'+' '.join(vals)+'\n')
        p=subprocess.run([str(root/'verify'),'256','3']+([] if name=='wave1' else ['300']),cwd=tmp,capture_output=True,text=True)
        assert p.returncode!=0 and 'PASS' not in p.stdout and 'runtime_error' in p.stderr,p
        print('REJECT',name,'coefficient +0.001',p.returncode,p.stderr.strip())
