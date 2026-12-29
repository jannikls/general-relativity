if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
from pathlib import Path
import tempfile, os, sys, re, subprocess as sp, csv
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
BASE=Path(__file__).resolve().parents[1]
def execute(source,args):
    # One C++ arithmetic worker per process. No nested parallelism.
    source=re.sub(r'(parallel_for_deterministic\([^,\n]+,\s*)8,',r'\g<1>1,',source)
    assert 'parallel_for_deterministic' not in source or not re.search(r'deterministic\([^,\n]+,\s*8,',source)
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/'check'
        unit=Path(t)/'check.cpp'
        unit.write_text('#ifdef NDEBUG\n#error Assertions required\n#endif\n'+source)
        flags=['-std=c++20','-Wall','-Wextra','-Werror','-pthread','-O2','-fno-fast-math','-ffp-contract=off',
               '-I'+str(BASE/'libgrproof/include'),'-I'+str(Path.cwd())]
        for prefix in [os.getenv('FLINT_PREFIX'),'/opt/homebrew','/usr/local']:
            if prefix and (Path(prefix)/'include/flint/arb.h').exists():
                flags+=['-isystem',str(Path(prefix)/'include'),'-L'+str(Path(prefix)/'lib')]
                break
        cxx=os.environ.get('CXX','clang++' if sys.platform=='darwin' else 'g++')
        sp.run([cxx,*flags,unit,'-o',exe,'-lflint','-lmpfr','-lgmp'],check=True)
        def run(arg):
            a=sp.run([exe,arg],capture_output=True)
            if a.returncode:raise RuntimeError((arg[:55],a.returncode,a.stderr[-2000:]))
            return a.stdout,a.stderr
        with ThreadPoolExecutor(int(os.environ.get('KN_JOBS','1'))) as pool:
            return list(pool.map(run,args))
def compare(d,stem,args,expected=None):
    os.chdir(BASE/d)
    out=execute(Path(stem+'.cpp').read_text(),args)
    assert all(not e and o for o,e in out)
    if expected is None: expected=Path(stem+'.log').read_bytes()
    assert b''.join(o for o,e in out)==expected,stem
    print('PASS',d,stem,len(args),'work units')
def flux():
    jobs=[[] for _ in range(16)]
    with (BASE/'angular/open.csv').open() as f:
        for i,r in enumerate(csv.DictReader(f)):
            x,y=[Fraction(r['sigma_over_m_'+edge]) for edge in ['lo','hi']]
            assert (x*2048).denominator==(y*2048).denominator==1
            j=(i-551)//8 if 551<=i<567 else 2+i%14
            jobs[j].append(f"{i} {r['m']} {r['ell']} {float(x)} {float(y)} {r['gamma_cap']}")
    compare('flux','barrier',['\n'.join(v) for v in jobs])
    small=[];expected=[]
    with (BASE/'flux/open.csv').open() as f:
        for k,r in enumerate(csv.DictReader(f)):
            j=int(r['input_index_0based']);m=int(r['m'])
            i=int(Fraction(r['sigma_over_m_lo'])*256)
            small.append(f'{j} {m} {m} {i} {i+1}')
            expected.append(f'{j} {m} {i} OK\n')
    assert len(small)==91
    compare('flux','small',small,''.join(expected).encode())
if __name__=='__main__':
    kind=sys.argv[1]
    if kind=='spin': compare('spin','fixed',[(BASE/'spin/trial').read_text().strip()])
    elif kind=='flux': flux()
    elif kind in ('global','sectors'):compare('angular',kind,list(map(str,range(16))))
    else: raise ValueError(kind)
