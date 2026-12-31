#!/usr/bin/env bash
# All corruptions are made in a temporary directory.
set -euo pipefail
ulimit -c 0
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cp *.csv *.txt verify.cpp check_results.py "$tmp/"
cd "$tmp"
py=${PYTHON:-python3}
g++ -std=c++17 -O2 verify.cpp -lflint -o baseline
./baseline > positive.txt
cmp positive.txt arb_linux.txt
if "$py" -B -O check_results.py >disabled.txt 2>&1; then exit 1;fi
grep -q RuntimeError disabled.txt
"$py" -B check_results.py >fresh.txt
cmp fresh.txt comparison.txt >&2
"$py" -B - > tests.txt <<'PY'
import sys,pathlib,subprocess,csv,io,os
from pathlib import Path
targets=[
 ('refined_arm.csv',3,'Q','-1'),('refined_linux.csv',3,'shell_margin','0'),
 ('refined_arm.csv',3,'divT','1'),('refined_linux.csv',6,'Ham_over_eps','0.01'),
 ('weak.csv',3,'Q','0.01'),('controls_arm.csv',3,'exp','0.05'),
 ('arb_arm.txt',0,None,'FAIL'),('tensor.txt',0,None,'FAIL'),('lean.txt',0,None,'FAIL'),
 ('refined_linux.csv',3,'J_over_eps2','0'),('refined_arm.csv',3,'M_over_eps','7'),
 ('refined_arm.csv',3,'CK_over_eps','1'),('refined_linux.csv',6,'flux_over_eps','1'),
 ('weak.csv',3,'dm','-7'),('weak.csv',3,'Jscaled','1'),
 ('high_linux.csv',3,'J','0'),('refined_arm.csv',3,'divT','-3'),
 ('arb_all',0,None,'all three logs empty'),('refined_linux.csv',3,'dArea16_over_eps3','0.9'),
 ('refined_arm.csv',1,'Q','-1'),('refined_arm.csv',3,'Ham','0.0')]
for file,i,k,v in targets:
    files=list(Path().glob('arb_*.txt')) if file=='arb_all' else [Path(file)]
    original=[p.read_bytes() for p in files]
    try:
        for p in files:
            if k:
                data=list(csv.reader(p.read_text().splitlines()))
                idx=data[0].index(k)
                assert data[i][idx]!=v
                data[i][idx]=v
                with p.open('w') as f: csv.writer(f).writerows(data)
            else: p.write_text('' if file=='arb_all' else v)
        p=subprocess.run([sys.executable,'-B','check_results.py'],text=True,capture_output=True)
        if p.returncode: assert 'AssertionError' in p.stderr,p.stderr
        print(file,i,k,v,'REJECT' if p.returncode else 'SURVIVED',p.stderr.strip().splitlines()[-1][:60] if p.returncode else '')
    finally:
        for p,data in zip(files,original):p.write_bytes(data)
src=Path('verify.cpp').read_text()
for old,new in [('m*mu(m)*span','m*mu(m)/10*span'),('3000*eps','1000*eps'),('472*eps','700*eps'),('655*eps','950*eps'),('R(65)/100','R(67)/100'),('R(1)/100000);','R(1)/100000000);'),('m*mu(m)*span','-1*m*mu(m)*span'),('m*mu(m)*span','2*m*mu(m)*span'),('m*mu(m)*span','m*mu(m)*R(3)/2*span'),('dm=energy*mu','dm=energy*R(9)/10*mu')]:
    assert src.count(old)==1,old
    Path('changed.cpp').write_text(src.replace(old,new))
    subprocess.run(['g++','-std=c++17','-O1','changed.cpp','-lflint','-o','changed'],check=True)
    p=subprocess.run(['./changed'],capture_output=True,text=True)
    if p.returncode:assert 'interval separation failed' in p.stderr,p.stderr
    print('Arb',old,'=>',new, 'REJECT' if p.returncode else 'SURVIVED',p.stderr.strip())
PY
cat tests.txt
test "$(grep -c REJECT tests.txt)" = 31
! grep -q SURVIVED tests.txt
