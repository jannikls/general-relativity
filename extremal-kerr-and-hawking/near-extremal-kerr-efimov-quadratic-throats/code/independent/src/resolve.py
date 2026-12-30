"""Generate the high-precision instance of the independent Taylor solver."""
from pathlib import Path
src=Path('radial.cpp').read_text().split('int main(')[0]
for old,new in [('Z=72','Z=168'),('486:606','486:1140'),('1e-124','1e-165'),('148:218','148:564'),('1e-48','1e-136'),('s.str(51)','s.str(145)'),('angle.str(51)','angle.str(145)'),('theta.str(51)','theta.str(145)')]:
 assert src.count(old)==1
 src=src.replace(old,new)
Path('precision.hpp').write_text(src)
