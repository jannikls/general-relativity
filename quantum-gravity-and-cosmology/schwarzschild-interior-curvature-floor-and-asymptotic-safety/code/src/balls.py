import sys,os,subprocess,resource,json,platform
from pathlib import Path
assert __debug__ and sys.argv[1] in ('verify','horizon')
extra=sys.argv[1]=='horizon'
if os.getenv('CHECK_MEMORY_LIMIT')=='1':
    group=Path('/sys/fs/cgroup')/Path('/proc/self/cgroup').read_text().strip().split(':')[-1].lstrip('/')
    cap=int((group/'memory.max').read_text())
    assert 0 < cap <= 2400000000 and int((group/'memory.swap.max').read_text())==0
    print('cgroup.limit',cap,file=sys.stderr)
mac=platform.system()=='Darwin'
cc='clang++' if mac else 'g++'
inc=['-I/opt/homebrew/include','-L/opt/homebrew/lib'] if mac else []
print(subprocess.check_output([cc,'--version'],text=True).splitlines()[0],platform.platform(),file=sys.stderr)
os.environ.update(ASAN_OPTIONS='halt_on_error=1:quarantine_size_mb=32:detect_leaks='+('0' if mac else '1'),UBSAN_OPTIONS='halt_on_error=1:print_stacktrace=1')
def run(args,expected=0):
    p=subprocess.run(args,text=True,capture_output=True)
    rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/(1048576 if mac else 1024)
    print(' '.join(args),p.returncode,'max_child_MiB=%.2f'%rss,p.stderr.strip(),file=sys.stderr)
    assert p.returncode==expected and rss < 7500
    return p
mutations=([('sheet','sheet'),('mass','scalar mass'),('charge','Weyl charge'),('trace','pre-root')] if extra else
           [('cross','event signs'),('sign','Euclidean slope'),('law','first law deficit'),('trace','Einstein crossing')])
files={}
for mode,flags in [('release',['-O3','-DNDEBUG']),('san',['-O1','-g','-fno-omit-frame-pointer','-fsanitize=address,undefined','-fno-sanitize-recover=all']+([] if mac else ['-no-pie']))]:
    run([cc,'-std=c++17','-Wall','-Wextra','-Werror']+inc+flags+['verify.cpp','-lflint','-lmpfr','-lgmp','-o',mode])
    for bits in ['256','512']:
        cmd=['./'+mode,bits]
        p=run(cmd)
        assert not p.stderr and len(p.stdout.splitlines())==(94 if extra else 264)
        files[mode+'.'+bits]=p.stdout
        for mut,why in mutations:
            assert run(cmd+[mut],42).stderr=='REJECT '+why+'\n'
if os.getenv('CHECK_MEMORY_LIMIT')=='1':
    print('cgroup.peak',(group/'memory.peak').read_text().strip(),file=sys.stderr)
print(json.dumps(files))

