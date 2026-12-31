"""Execute every calculation with assertions and warnings as errors."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
os.chdir(root)
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OMP_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", PYTHONHASHSEED="0")
commands = ['kerr/solve_slice','kerr/derive_kerr_slice','kerr/verify_all',
            'checks/geometry','checks/uniform_rate','checks/volume',
            'magnetic/axial_l1_solve','magnetic/order_chi2_binding',
            'magnetic/verify_all','checks/tensors','checks/drift_check',
            'checks/numerics','magnetic/profiles']
save = sys.argv[1:] == ['--record']
if sys.argv[1:] and not save:
    raise SystemExit('usage: python verify.py [--record]')
if save:
    Path('certificates').mkdir(exist_ok=True)
with tempfile.TemporaryDirectory() as tmp:
    dst = Path(tmp)
    for name in commands:
        src = Path(name+'.py')
        if name=='kerr/solve_slice':
            src = Path(shutil.copy(src,dst))
        out = subprocess.check_output([sys.executable,'-B','-W','error',str(src)],env=env)
        if name=='kerr/solve_slice':
            for item in ('kerr_bridge_table.csv','growth.svg'):
                assert (dst/item).read_bytes()==(root/'kerr'/item).read_bytes(),item
        if save:
            ext = '.csv' if name.endswith('profiles') else '.txt'
            Path('certificates',name.replace('/','-')+ext).write_bytes(out)
        print('PASS',name,flush=True)
print('PASS',len(commands),'of',len(commands),'programs including byte-for-byte regeneration')
