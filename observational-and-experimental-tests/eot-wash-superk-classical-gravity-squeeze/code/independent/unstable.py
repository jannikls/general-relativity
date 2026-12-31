"""Reproduce the rejected curvature choice on a tiny sample, in an isolated file."""
from pathlib import Path
import tempfile,subprocess as sp,os
with tempfile.TemporaryDirectory(dir='.work') as d:
 d=Path(d).resolve()
 s=Path('independent/bootstrap.cpp').read_text()
 assert 'max(0.,curvature[j])' in s
 (d/'negative.cpp').write_text(s.replace('max(0.,curvature[j])','max(-.25*deriv->info[j][j],curvature[j])').replace('assert(isfinite(improvement));',''))
 sp.run(['clang++','-std=c++17','-pthread','-O3',d/'negative.cpp','-o',d/'negative'],check=True,env=dict(os.environ,TMPDIR=str(d),CLANG_MODULE_CACHE_PATH=str(d/'cache')))
 r=sp.check_output([d/'negative','1000','8'],text=True)
 print(r)
 failed=sum(int(row.split()[-1]) for row in r.splitlines() if row.startswith('test '))
 assert failed>160
 print('REJECTED by convergence check',failed,'of 16000 fits')
