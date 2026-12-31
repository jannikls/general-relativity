"""Verify the refined C++ inputs. With --run, stream a fresh refined run to standard output."""
import hashlib, re, shutil, subprocess, sys, tempfile
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]
def transform(p):
    data=p.read_text()
    if p.suffix=='.cpp':
        assert data.count('long scale=1000000;')==1
        data=data.replace('1000000;', '100000000;').replace('])*1000000*10/','])*100000000*10/')
        data=data.replace('int n=18','int n=36').replace('.str(20)','.str(36)').replace('.str(8)','.str(24)')
    return data.encode()
def main():
    src=root/'src'
    inputs={p.name:transform(p) for p in src.iterdir() if p.suffix in {'.hpp','.cpp'}}
    sha={k:hashlib.sha256(v).hexdigest() for k,v in inputs.items()}
    for h in ('arm64','x86_a','x86_b'):
        s=(root/'independent/logs'/('volume-'+h+'.log')).read_text()
        assert {k:d for d,k in re.findall(r'^([0-9a-f]{64})  (\w+\.(?:cpp|hpp))$',s,re.M)}==sha
        assert s.count('\nPASS ')==68 and s.count('\nRAW ')==204
    print('PASS refined source digests and record counts on three systems',file=sys.stderr)
    if '--run' not in sys.argv:return
    with tempfile.TemporaryDirectory(dir=root) as folder:
        d=Path(folder)
        for k,v in inputs.items():(d/k).write_bytes(v)
        shutil.copyfile(src/'build.sh',d/'build.sh')
        for driver,n in [('main',28),('odd_main',6)]:
            subprocess.run(['bash','build.sh',driver],cwd=d,check=True)
            assert int(subprocess.check_output(['./release'],cwd=d))==n
            for bits in ('256','512'):
                for j in range(n):
                    subprocess.run(['./release',bits,str(j)],cwd=d,check=True)
if __name__=='__main__':main()
