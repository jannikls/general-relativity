"""Stream jobs over SSH. Run from the package root in a disposable copy."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import ast, os, re, shlex, subprocess, sys
from pathlib import Path
src=Path.cwd()
logs=src/'logs'
quote=shlex.quote
wrapper=r'''
set -eu
base=/tmp
d=$(mktemp -d "$base/rotation.XXXXXXXXXX")
cleanup() { cd /; rm -rf -- "$d"; test ! -e "$d"; echo "removed $d" >&2; }
trap cleanup EXIT
trap 'exit 130' HUP INT TERM
cd "$d"
export TMPDIR="$d" TMP="$d" TEMP="$d" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 FLINT_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ -n "${PYTHONOPTIMIZE:-}" ]; then echo "Verification requires Python assertions" >&2; exit 2; fi
'''
def lean_env():
    return ('export PATH='+quote(os.environ['LEAN_BIN'])+':"$PATH"\n'
            'export LEAN_PATH=$(printf "%s:" '+quote(os.environ['MATH_PACKAGES'])+'/*/.lake/build/lib/lean)\n'
            'hostname\nlean --version | grep "Lean (version 4.37.1,"\nlean -j3 --stdin')
def send(role,tag,data,cmd=None,code=0):
    key=role.upper()
    alias=os.getenv(key+'_HOST','studio' if role=='studio' else '')
    assert role in ('studio','nodeb','nodec','formal') and alias and not alias.startswith('-')
    env=''
    if role=='formal':
        assert cmd==lean_env()
    else:
        if role!='studio':
            env='ulimit -v 1950000; echo virtual KiB cap $(ulimit -v)\n'
        if cmd is None:
            runner=os.getenv(key+'_PYTHON','python3')
            env+='export PYTHONPATH='+quote(os.getenv(key+'_PYTHONPATH',''))+'\n'
            cmd=('' if role=='studio' else '/usr/bin/time -f "maxrss_kib %M" ')+quote(runner)+' -B -'
    p=subprocess.run(['ssh','-o','BatchMode=yes','-o','UpdateHostKeys=no','-o','StrictHostKeyChecking=yes',
                      '-o','ControlMaster=no','-o','ControlPath=none',alias,'bash -c '+quote(wrapper+env+cmd)],
                     text=True,input=data,capture_output=True)
    out=p.stdout+p.stderr
    (logs/(role+'.'+tag)).write_text(out)
    print(role,tag,p.returncode,out[-130:],flush=True)
    assert p.returncode==code and re.search(r'^removed /[^/]+/rotation\.\w+$',p.stderr,re.M),out[-1500:]
    return out
def formal():
    s=(src/'formal/Certificate.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==len(set(names))==76 and not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide|sorryAx)\b',s)
    o=send('formal','lean',s+'\n'+'\n'.join('#print axioms Penrose.'+n for n in names)+'\n',lean_env())
    assert not re.search('error:|warning:|sorryAx',o) and re.findall(r"^'Penrose\.(\w+)' depends on axioms: \[propext, Classical.choice, Quot.sound\]$",o,re.M)==names
    print('76 checked')
    cases=ast.literal_eval((src/'formal/mutations.py').read_text().split('cases=')[1])
    assert len(cases)==18
    lines=[]
    for negative in [False,True]:
        t='import Mathlib\nopen MeasureTheory\nnamespace Penrose\n'
        starts=[]
        for i,(name,old,new) in enumerate(cases):
            block=('theorem '+name+' '+s.split('theorem '+name+' ',1)[1].split('\n\n',1)[0])
            assert block.count(old)==1
            if negative: block=block.replace(old,new)
            starts.append(t.count('\n')+1)
            t+=block.replace('theorem '+name+' ','theorem mutant'+str(i)+' ')+'\n\n'
        starts.append(t.count('\n')+1)
        o=send('formal','mutants' if negative else 'controls',t+'end Penrose\n',lean_env(),int(negative))
        assert not re.search(r'unknown identifier|timeout|unexpected token|failed to synthesize|sorryAx',o,re.I)
        errors=[int(n) for n in re.findall(r':(\d+):\d+: error:',o)]
        for a,b,(name,old,new) in zip(starts,starts[1:],cases):
            inside=[e for e in errors if a<=e<b]
            assert bool(inside)==negative
            lines.append(f'{name} lines {a}-{b-1} '+(f'{old} -> {new} rejected at {inside}' if negative else 'control passed'))
    (logs/'lean-mapping.log').write_text('\n'.join(lines)+'\n')
def tables():
    return 'TABLES='+repr({f.stem:f.read_text() for f in (src/'weights').glob('*.txt')})+'\n'
def numerics(host,jobs):
    for job in jobs:
        out=send(host,job,tables()+(src/('src/'+job+'.py')).read_text())
        for b in [256,512]: assert out.count(job.upper()+' PASS '+str(b))==1
        if job=='profile': assert out.count('PSD/POS/left PASS')==18
def cpp():
    source=(src/'numerics/test.cpp').read_text()
    command="""cat > test.cpp
c++ -std=c++17 -O2 -Wall -Wextra -pthread test.cpp -o probe || exit 5
echo compiled
./probe"""
    out=send('nodec','cpp',source,command)
    assert 'PASS 3 workers and main' in out
    for key,old,new in [('w1','+2*hw*sq(u-S*U)','+hw*sq(u-S*U)'),('flux','spin/(2*n)-a','spin/(4*n)-a'),('hull','before.moment<after.moment','before.moment>after.moment')]:
        assert source.count(old)==1
        o=send('nodec','mutant-'+key,source.replace(old,new),command,1)
        assert 'compiled' in o and 'PASS' not in o
        with (logs/('nodec.mutant-'+key)).open('a') as log:
            print(old,'->',new,'probe exit 1, no PASS',file=log)
def negatives():
    jobs='PROF='+repr((src/'src/profile.py').read_text())+'\nCONS='+repr((src/'src/constants.py').read_text())+'\n'
    o=send('nodec','negative',tables()+jobs+Path('checks/negative.py').read_text())
    assert '21/21 intended numerical rejections PASS' in o
    o=send('nodec','guard',tables()+jobs+"""
TABLES['new']=TABLES['new'].replace('640100000','641000000',1)
for name,src in [('profile',PROF),('constants',CONS)]:
    try:
        exec(compile(src,name,'exec',optimize=1),{'TABLES':TABLES})
    except SystemExit as exc:
        assert 'assertions' in str(exc)
        print(name,'optimized execution blocked',exc)
    else:
        raise AssertionError(name)
""")
    assert o.count('optimized execution blocked')==2
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='lean': formal()
    elif arg=='geometry': cpp()
    elif arg in ('arb','profile','constants'):
        for role in sys.argv[2:] or ['studio','nodeb','nodec']:
            assert role in ('studio','nodeb','nodec')
            numerics(role,['profile','constants'] if arg=='arb' else [arg])
    elif arg=='negative': negatives()
    elif arg in ('independent','bounds','jump'):
        send('nodeb' if arg=='jump' else 'nodec',arg,tables()+Path('checks/'+arg+'.py').read_text())
    else: raise ValueError(arg)
