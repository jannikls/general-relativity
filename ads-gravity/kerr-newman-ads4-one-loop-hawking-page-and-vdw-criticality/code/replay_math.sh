#!/bin/bash
# Intended only for a fresh remote working directory on Linux.
set -euo pipefail
case "$1" in 256|512) ;; *) exit 2 ;; esac
umask 077
ulimit -v 1000000
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for source in geometry operators integrals thermo; do
    python -u "$source.py"
done
python -u curve.py "$1"
python -u stress.py "$1"
exec python - "$1" <<'PY'
import sys,hashlib,json
from fractions import Fraction
from pathlib import Path
if not __debug__:
    raise RuntimeError('Assertions disabled')
bits=int(sys.argv[1])
files=['geometry','operators','integrals','thermo','curve'+str(bits),'stress'+str(bits)]
data={}
for f in files:
    d=json.loads(Path(f+'.json').read_text())
    assert set(d['source'])=={'common.py',f.rstrip('0123456789')+'.py'}
    for name,checksum in d['source'].items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==checksum
    assert d['version']=={'python':'3.12.3','sympy':'1.14.0','python-flint':'0.9.0'}
    data[f]=d
assert [sum(data[f]['zero_tests'].values()) for f in files]==[69,26,22,46,0,0]
r=data['curve'+str(bits)]['result']
assert r['bits']==bits and r['N']=={256:96,512:181}[bits]
assert r['columns']=='P T minus_v minus_R minus_TL bare_EM bare_nu K R0 quartic Mhh_d Mhhhh minus_dlogPhi dR0_cubed minus_dx'.split()
assert r['denominator']==10**8 and r['closed_form_comparisons']==384
lo,hi=map(Fraction,r['kerr_bracket'])
def cubic(s):return 8*s**3+10*s**2+2*s-1
assert 0<lo<hi and cubic(lo)<0<cubic(hi) and hi-lo==Fraction(1,10**6*2**bits)
assert Fraction(r['start'])==Fraction(1,6) and 4096*Fraction(r['step'])==hi-Fraction(1,6)>0
rows=[list(map(int,s.split(','))) for s in r['box_lower_csv']]
assert len(rows)==r['boxes']==4096 and all(len(row)==len(r['columns']) for row in rows)
assert [min(col) for col in zip(*rows)]==r['lower'] and min(r['lower'])>0
assert len(r['upper'])==len(r['columns']) and all(max(col)<=u for col,u in zip(zip(*rows),r['upper']))
stress=data['stress'+str(bits)]['result']
assert stress['bits']==bits and stress['HP_points_per_content']==4489 and stress['bare_negative']==[3695,3683]
assert len(stress['quadrature'])==6 and len(stress['physical_scales'])==3
print('binding and interval ledger OK',bits,'bits')
PY
