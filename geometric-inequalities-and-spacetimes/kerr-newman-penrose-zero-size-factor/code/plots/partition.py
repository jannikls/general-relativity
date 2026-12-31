"""Export accepted rational rectangles for drawing. Run from the package root."""
if not __debug__:raise SystemExit("Assertions required")
from pathlib import Path
src=Path('src/domain.py').read_text()
with open('plots/partition.txt','w') as stream:
    for label in ('IMCF','BKS'):
        key="count['"+label+"']+=1"
        assert src.count(key)==1
        src=src.replace(key, "print('"+label+"',a,b,l,h,file=stream);"+key)
    exec(src.replace('[256,512]','[256]'))
