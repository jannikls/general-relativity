"""Recompile the arithmetic checks with Clang and compare the entire transcripts."""
from pathlib import Path
import os,json,sys,subprocess as sp,hashlib,platform,resource,shlex
def digest(b):return hashlib.sha256(b).hexdigest()
def run():
    assert __debug__
    os.chdir(Path(__file__).resolve().parent)
    info=sp.check_output(['clang++','--version'],text=True).splitlines()[0]
    inc=shlex.split(os.environ.get("CPPFLAGS",""))
    link=shlex.split(os.environ.get("LDFLAGS",""))
    ver=sp.check_output(["clang++",*inc,"-E","-dM","-x","c++","-"],input="#include <flint/flint.h>\n",text=True)
    data=dict(platform=platform.system()+" "+platform.machine(),compiler=info,flint=next(l.split()[-1].strip('"') for l in ver.splitlines() if l.startswith('#define FLINT_VERSION ')),results={})
    import tempfile
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        exe=Path(tmp,'program').resolve()
        for d,file in [('reduction','cert/check.cpp'),('bridge','cert/bridge.cpp'),('independent','check.cpp')]:
            if d=='independent':
                Path(tmp,'trial.txt').write_bytes(Path('reduction/cert/flux8_4.txt').read_bytes())
            for mode in (['independent'] if d=='independent' else ['release','sanitized']):
                flags={'independent':'-O3 -ftrapv','release':'-O3 -DNDEBUG','sanitized':'-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -ftrapv'}[mode].split()
                opts=['-std=c++20','-Wall','-Wextra','-Werror','-fno-omit-frame-pointer',*flags]
                sp.run(['clang++',*opts,*inc,'-isystem','.',str(Path(d,file)),*link,'-o',str(exe),'-lflint','-lmpfr','-lgmpxx','-lgmp'],check=True)
                for bits in ['256','512']:
                    b=sp.check_output([str(exe),bits],cwd=tmp if d=='independent' else d)
                    name='independent/independent' if d=='independent' else d+'/logs/arb'
                    assert b.endswith(b'PASS\n') and b==Path(name+bits+'.log').read_bytes(),(d,mode,bits)
                    rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
                    if platform.system()=='Darwin':rss=(rss+1023)//1024
                    assert rss<7000000
                    key=' '.join((d,mode,bits))
                    data['results'][key]=dict(sha256=digest(b),flags=opts,peak_kib_so_far=rss)
                    print(key,'PASS',rss,file=sys.stderr,flush=True)
    print(json.dumps(data,indent=2))
if __name__=='__main__':run()
