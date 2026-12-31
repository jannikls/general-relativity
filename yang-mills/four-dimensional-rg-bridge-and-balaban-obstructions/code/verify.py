"""Offline release checks. No network access or compilation."""
from pathlib import Path
import hashlib,sys,subprocess as sp,os,json
if not __debug__:raise SystemExit('Python assertions must be enabled')
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def inventory():
    files=sorted(p.as_posix() for p in Path('.').rglob('*') if p.is_file() and p.as_posix()!='SHA256SUMS' and '__pycache__' not in p.parts)
    assert all(not p.is_symlink() for p in Path('.').rglob('*'))
    assert Path('SHA256SUMS').read_text().splitlines()==[sha(p)+'  '+p for p in files]
    print('Internal SHA256 inventory:',len(files),'OK',flush=True)
def receipts():
    logs={}
    for d in ('bridge','reduction'):
        outputs=[]
        for bits in ('256','512'):
            path=d+'/logs/arb'+bits+'.log'
            row=Path(path).read_text().splitlines()
            assert row[0]=='bits '+bits and row[-1]=='PASS'
            outputs.append(row[1:])
            for mode in ('release','sanitized'):logs[d+' '+mode+' '+bits]=sha(path)
        assert outputs[0]==outputs[1]
    for bits in ('256','512'):
        logs['independent independent '+bits]=sha('independent/independent'+bits+'.log')
    data=json.loads(Path('runs.json').read_text())
    inputs={str(p):sha(p) for p in Path('.').rglob('*') if p.is_file() and (p.suffix in ('.hpp','.cpp','.txt','.log') or p.name=='replay.py')}
    assert data['inputs']==inputs
    assert len(data['systems'])==3
    for run in data['systems']:
        assert run['scratch_removed'] and run['compiler'] and run['flint']
        assert logs=={k:r['sha256'] for k,r in run['results'].items()}
        for name,r in run['results'].items():
            assert 0<r['peak_kib_so_far']<7000000
            if 'sanitized' in name:assert {'-fsanitize=address,undefined','-ftrapv','-fno-sanitize-recover=all'}<=set(r['flags'])
    print('30 arithmetic receipts and source digests OK',flush=True)
def main():
    inventory()
    receipts()
    for path in ('reduction/check.py','bridge/check.py','independent/compare.py','lean/proofs.py','numbers_check.py'):
        f=Path(path)
        sp.run([sys.executable,'-B',f.name],cwd=f.parent,check=True)
    inventory()
    print('All checks passed')
if __name__=='__main__':main()

