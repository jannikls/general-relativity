from guard import archive, files
archive()
from pathlib import Path
import numpy as np
base=Path('evidence')
files=list(sorted((base/'arm64-run').glob('*.csv')))
if not (len(files)==13): raise AssertionError('crosshost.py check 5')
for f in files:
    a=np.loadtxt(f,delimiter=',')
    b=np.loadtxt(base/'linux-a'/f.name,delimiter=',')
    if not (a.shape==b.shape): raise AssertionError('crosshost.py check 9')
    worst=np.max(abs(a-b)/(1+abs(b)))
    idx=slice(15,18) if f.name.startswith('raw') else slice(9,12)
    if f.name=='turn.csv': idx=slice(1,3)
    if f.name=='events.csv': idx=slice(1,13,4)
    print(f.name,a.shape,'scaled_max',worst,'abs_max_P_or_turn',np.max(abs(a[:,idx]-b[:,idx])))
    if not (worst<1.e-9): raise AssertionError('crosshost.py check 15')
print('PASS')
