"""Numerical controls. Mutation of candidates is in memory or inside disposable working copies."""
from integrity import T
from pathlib import Path
import tempfile,subprocess,shutil,resource,os,sys
def independent():
    import sphere,finite
    for func,name in [(sphere.rt,'rt21'),(sphere.rt,'rt33'),(sphere.extreme,''),(finite.check,'j286.51970'),(finite.check,'wave2')]:
        try:func(*([name] if name else []),True)
        except ValueError as e:
            assert 'residual' in str(e)
            print('REJECT independent',name or 'extreme',e,flush=True)
        else:raise AssertionError(name)
def replay(root):
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        w=Path(temp)
        for folder in ('src','inputs'):shutil.copytree(root/folder,w/folder)
        env=dict(os.environ,TMPDIR=temp,CLANG_MODULE_CACHE_PATH=temp+'/modules')
        subprocess.run(['sh','src/build.sh'],cwd=w,env=env,check=True)
        def run(name,edit,reason,full=False):
            p=w/'inputs'/(name+'.in')
            data=p.read_text()
            try:
                p.write_text(edit(data))
                assert p.read_text()!=data
                a=subprocess.run(['./verify','256','3']+([] if full else ['300']),cwd=w,env=env,capture_output=True,text=True,timeout=240)
                assert a.returncode!=0 and "PASS" not in a.stdout and reason in a.stderr,(a.returncode,a.stderr)
                print("REJECT C++",name,a.returncode,a.stderr.strip(),flush=True)
            finally:p.write_text(data)
        def delta(s):
            a,b=s.split('\n',1);v=b.split();v[0]=str(float(v[0])+.001)
            return a+'\n'+' '.join(v)+'\n'
        for name,reason in [('rt21','RT barrier'),('extreme','failed enclosure'),('j286.51970','finite gap'),('wave1','wave')]:
            run(name,delta,reason,name.startswith('wave'))
        run('rt23',lambda s:(w/'inputs/rt21.in').read_text(),'RT identity')
        run('bern',lambda s:'\n'.join('1 0 1 1 1 1 1' for _ in range(8))+'\n','Bernstein schema')
        run('bern',lambda s:s.replace('8800185000619512500000','-8800185000619512500000',1),'single Bernstein')
    assert not w.exists()
    print('local mutation tree removed')
if __name__=='__main__':
    independent();replay(T)
