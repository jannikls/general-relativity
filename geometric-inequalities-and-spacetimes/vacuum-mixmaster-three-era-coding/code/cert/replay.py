"""Run one native toolchain profile and write a fresh receipt outside the source tree."""
import sys, subprocess, os, io, contextlib, tempfile
from crosscheck import schedule, read_trace
from verify import *
profile=sys.argv[1]
out=Path(sys.argv[2]).resolve()
out.mkdir(exist_ok=True,parents=True)
files=snapshot()
job=dict(profile=profile,compiler=COMPILER[profile],commands=commands(profile),files=files,env=environment(profile))
os.environ.update(job["env"])
sys.stdin=io.StringIO(json.dumps(job))
with contextlib.redirect_stdout(io.StringIO()) as buf:
    worker()
result=json.loads(buf.getvalue())
info=result['info']
raw=result['trace'].encode()
audit(profile,info,raw,files)
check(raw==archive(TRACE.read_bytes(),profile),'primary mismatch')
verify(TRACE.read_bytes())
apple=profile=='darwin-clang'
extra=["-isystem","/opt/homebrew/include","-L/opt/homebrew/lib"] if apple else []
cmd=[COMPILER[profile],"-std=c++20","-O2","-Wall","-Wextra","-Werror",*extra,"independent.cpp","-lflint","-lmpfr","-lgmp","-o","independent"]
src=(HERE/'independent.cpp').read_bytes()
with tempfile.TemporaryDirectory(dir='/tmp',prefix='ixcheck-') as tmp:
    os.environ.update(TMPDIR=tmp,CLANG_MODULE_CACHE_PATH=tmp+'/cache')
    (Path(tmp)/'independent.cpp').write_bytes(src)
    def run(c,t=''):
        p=subprocess.run(c,cwd=tmp,capture_output=True,text=True,input=t,timeout=1800)
        if p.returncode or p.stderr:raise ValueError(p.stdout[-1000:]+p.stderr[-3000:])
        return p.stdout
    run(cmd)
    log='autonomous\n'+run(['./independent','--auto'])+'scheduled\n'+run(['./independent'],schedule())
check(not Path(tmp).exists(),'cleanup')
read_trace(log,'3.6.0' if apple else '3.0.1')
info["independent"]=dict(cmd=cmd,source=digest(src),schedule=digest(schedule().encode()),trace=digest(log.encode()))
(out/(profile+'.json')).write_text(json.dumps(info,sort_keys=True,indent=2)+'\n')
(out/(profile+'.txt')).write_text(log)
print(profile,info["compiler"],"verified",digest(raw),info["cleaned"])
