#!/bin/bash
# Called from the package root with the five original plots and four strain files.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
root=$PWD
d=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$d"' EXIT
cd "$d"
export T="$PWD" TMPDIR="$PWD/"
mkdir data evidence logs scratch
for item in papers checks src search; do ln -s "$root/$item" "$item"; done
ln -s "$root/data/strain" data/strain
cp "$root"/data/{O3*,holo_data*,Fig6Left*,s5_table*} data/
cp "$root/evidence/arm64.tsv" evidence/
cp papers/{1703.08503,1910.00593}.pdf data/{O3*,holo_data*,Fig6Left*} scratch/
python3 src/retrieve.py
python3 src/vectors.py
python3 src/release.py
python3 src/psd.py H_O4a H_O4b L_O4a L_O4b
python3 - "$root" <<'PY'
from pathlib import Path
import numpy as np,sys
files=[p for p in Path('data').iterdir() if p.is_file()]
assert len(files)==29,len(files)
for p in sorted(files):
    ref=Path(sys.argv[1])/p
    if p.read_bytes()==ref.read_bytes():
        print('identical',p)
        continue
    a,b=(np.loadtxt(q) for q in (p,ref))
    assert a.shape==b.shape
    if p.name.startswith(('grid_','psd_')):
        assert np.array_equal(a[:,0],b[:,0])
        np.testing.assert_allclose(a,b,rtol=2e-10,atol=0)
    else:
        np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-10,equal_nan=True)
    print('within tolerance',p)
print('All 29 replay inputs and tables checked')
PY
# Compare independent periodograms to the stored tables, not to the new FFT.
T="$root" python3 checks/power.py
T="$root" python3 checks/sky.py >logs/sky.log
T="$root" python3 checks/sensitivity.py
T="$root" python3 checks/diagnostics.py
python3 checks/vlti.py
