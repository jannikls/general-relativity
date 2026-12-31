"""Run in a fresh temporary copy, separate from the checked tree."""
from pathlib import Path
import subprocess as sp
import sys,hashlib,shutil,tempfile
if sys.flags.optimize:raise ValueError("assertions required")
def run(root,ok,marker):
    p=sp.run([sys.executable,'-B','code/verify.py'],cwd=root,capture_output=True,text=True)
    assert (p.returncode==0)==ok and marker in p.stdout+p.stderr,(p.stdout,p.stderr)
def digest(b):return hashlib.sha256(b).hexdigest()
here=Path.cwd()
run(here,True,'PASS')
with tempfile.TemporaryDirectory() as work:
    for kind in ('no manifest','repeated label','trailing token','changed decimal'):
        dst=Path(work)/kind
        shutil.copytree(here,dst)
        seal=dst/'SHA256SUMS'
        if kind=='no manifest':
            seal.unlink()
            marker='missing SHA256SUMS'
        else:
            contacts=dst/'logs/contact-minors.txt'
            old=contacts.read_bytes()
            if kind=='repeated label':
                contacts.write_bytes(old.replace(b'generic_8_4_0',b'pp_8_4_0',1))
                marker='minors.pop(name)'
            if kind=='trailing token':
                contacts.write_bytes(old+b' 1\n')
                marker='next(stream,None)'
            for receipt in (dst/'logs').glob('arb-*.txt'):
                t=receipt.read_text().replace(digest(old),digest(contacts.read_bytes()))
                if kind=='changed decimal':
                    t=t.replace('growth=[14.','growth=[24.',1)
                    marker='abs(mid-value)'
                    assert t!=receipt.read_text()
                receipt.write_text(t)
            # Synchronize receipt and manifest hashes, isolating semantic checks.
            files=[p for p in dst.rglob('*') if p.is_file() and p!=seal]
            seal.write_text(''.join(f'{digest(p.read_bytes())}  {p.relative_to(dst)}\n' for p in sorted(files)))
        run(dst,False,marker)
        print('REJECTED',kind)
print('PASS')
