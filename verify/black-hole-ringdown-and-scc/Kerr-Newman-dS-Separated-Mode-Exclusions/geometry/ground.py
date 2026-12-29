"""Check the real mass bracket and optionally recompile both versions in a temporary directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
here = root/'geometry'
source = (root/'r3/axis/cert/base.cpp').read_bytes()
if source.count(b'int main(') != 1:
    raise ValueError('unexpected transfer source')
source = source.replace(b'int main(', b'int upstream_main(') + b'\n' + (here/'ground.cpp').read_bytes()
inputs = {'main.cpp': source}
for name in ['arb_core.hpp', 'ode_taylor.hpp']:
    f = 'include/grproof/'+name
    inputs[f] = (root/f).read_bytes()
def sha(b):
    return hashlib.sha256(b).hexdigest()

def verify(run):
    rec = json.loads((here/'ground.json').read_text())
    if rec['inputs'] != {n:sha(b) for n,b in inputs.items()}:
        raise ValueError('source hashes')
    output = (here/'ground-release.txt').read_bytes()
    if output != (here/'ground-sanitize.txt').read_bytes() or len(output) != rec['bytes']:
        raise ValueError('paired outputs')
    if rec['outputs'] != {k:sha(output) for k in ('release','sanitize')}:
        raise ValueError('output hashes')
    rows = re.findall(rb'\[(-?\d+),(-?\d+)\]e-12',output)
    if len(rows) != 3 or not output.startswith(b'128 closed w cells'):
        raise ValueError('mass table')
    for s,(l,u) in zip([1,-1,1],rows,strict=True):
        if not (int(l)<=int(u) and int(l)*s>0 and int(u)*s>0):
            raise ValueError('sign failure')
    if run:
        env = dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GRPROOF_LOCAL_MAX_THREADS='2')
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            for name,b in inputs.items():
                target=directory/name
                target.parent.mkdir(exist_ok=True,parents=True)
                target.write_bytes(b)
            for k,flags in rec['builds'].items():
                subprocess.run(['g++',*rec['flags'],*flags,'main.cpp','-o',k,*rec['link']],check=True,cwd=directory,env=env)
                p=subprocess.run(['./'+k],cwd=directory,env=env,check=True,capture_output=True)
                if p.stdout!=output or p.stderr:
                    raise ValueError('ground output differs')
    print('PASS 128 ground cells, opposite endpoint signs and positive frequency derivative')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',action='store_true',help='compile and execute both builds')
    verify(parser.parse_args().run)
