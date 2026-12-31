"""Fresh C++ negative tests. Each edit must reach its intended failed inequality."""
import os
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', GRPROOF_LOCAL_MAX_THREADS='2')
ROOT=Path(__file__).resolve().parent
def test():
    source=(ROOT/'damping.cpp').read_text()
    with TemporaryDirectory() as work:
        for original,replacement,reason in (
            ('constexpr int N=400;', 'constexpr int N=120;', 'unresolved south cell'),
            ('R(1)/65536;', 'R(1)/32768;', 'unresolved south cell'),
            ('goal=rat(2721,', 'goal=rat(2727,', 'unresolved south cell'),
            ('lambda=ten(16);','lambda=ten(13);','bulk y failed'),
            ('Dr[i]=A*T[i]-xi*b*ax[i];','Dr[i]=A*T[i]+xi*b*ax[i];','metric inverse')):
            if source.count(original)!=1:
                raise ValueError(original)
            (Path(work)/'trial.cpp').write_text(source.replace(original,replacement))
            run(['clang++','-std=c++20','-Wall','-Wextra','-Werror','-O1','trial.cpp',
                 '-o','trial','-lflint','-lmpfr','-lgmp'],cwd=work,timeout=120,check=True)
            result=run(['./trial'],cwd=work,timeout=180,capture_output=True,text=True)
            if result.returncode!=1 or reason not in result.stderr or 'DAMPING PASS' in result.stdout:
                raise RuntimeError((replacement,result.returncode,result.stderr[-500:]))
            print('Rejected',replacement,'at',reason,flush=True)
if __name__=='__main__':
    test()
