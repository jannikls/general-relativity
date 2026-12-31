"""Confirm that independent transcript checks reject altered claims without using file hashes."""
import csv, io, re, shutil, subprocess, sys, tempfile
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parents[1]
def reject(folder, name, mutate):
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)/folder
        shutil.copytree(root/folder,d)
        mutate(d)
        p=subprocess.run([sys.executable,'-B','verify.py'],cwd=d,text=True,capture_output=True)
        assert p.returncode==1 and 'AssertionError' in p.stderr, (name,p.stderr)
        print('REJECT',name)
def csv_fault(d):
    p=d/'data/master.csv'
    rows=list(csv.reader(io.StringIO(p.read_text())))
    rows[1][1]='[0.1234 +/- 1e-12]'
    with p.open('w') as f:csv.writer(f).writerows(rows)
def change(pattern, value, selection):
    def edit(d):
        files=list(d.glob('logs/'+selection))
        assert files
        for p in files:
            s,n=re.subn(pattern,lambda m:m[1]+value,p.read_text(),flags=re.M)
            assert n>0
            p.write_text(s)
    return edit
reject('geometry','incorrect CSV transmission',csv_fault)
reject('geometry','shared left endpoint error',change(r'^(900_left )\[.*\]','[.736 +/- 1e-40]','latitude-*.log'))
reject('polar','excess discrepancy',change(r'^(MODE 990 0 2 2 1180 .* err )\[.*\]','[2e-48 +/- 1e-56]','modes-*.log'))
reject('polar','excess infinite loss',change(r'^(INFINITE 500 )\[.*\]','[6e-8 +/- 1e-18]','tail-*.log'))
reject('polar','wrong sector',change(r'^(MODE 990 0 2 2 1180 )P','S','modes-*.log'))
reject('polar','wrong node count',change(r'^(LOW 256 500 2 460 9350 136 )31','30','low-*.log'))
reject('polar','altered PV width',change(r'^(PV 512 900 width )\[.*?\]','[.7 +/- 1e-12]','pv-*.log'))
reject('polar','excess PV correction',change(r'^(PV 256 900 .* correction )\[.*?\]','[.000221 +/- 1e-11]','pv-*.log'))
reject('polar','missing spectral rejection',change(r'^(REJECT 2 )57','56','modes-*.log'))
p=subprocess.run([sys.executable,'-B','geometry/src/gauge.py','--undisplaced'],cwd=root,text=True,capture_output=True)
assert p.returncode==1 and 'AssertionError: shear on moved surface must vanish' in p.stderr
print('REJECT fixed screen')

