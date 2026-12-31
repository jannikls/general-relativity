#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
python3 - <<'PY'
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
import tempfile, subprocess, shutil,sys
with tempfile.TemporaryDirectory() as name:
    d=Path(name)
    for sub in ['lean','data']: (d/sub).mkdir()
    shutil.copytree('src',d/'src')
    (d/'logs').symlink_to(Path('logs').resolve(),target_is_directory=True)
    for args in (['src/assemble.py','--reference'],['src/validate.py'],['src/cover.py']):
        result=subprocess.check_output([sys.executable,*args],cwd=d)
        if args[0]=='src/cover.py':
            assert result==Path('Table.md').read_bytes()
        else:
            assert result.endswith(b'PASS\n')
    for f in ('data/cover.csv','lean/Rows.lean'):
        assert Path(f).read_bytes()==(d/f).read_bytes()
PY
grep -qx 'PASS 42 mutations' results/formal/test.log
grep -qx 'PASS 12 independent mutations' results/formal/checks.log
test "$(wc -l <results/formal/axioms.log)" -eq 123
test "$(grep -hc '^theorem ' lean/{Spectral,ComparisonAxis,JoinAxis}.lean | awk '{s+=$1}END{print s}')" -eq 123
python3 - <<'PY'
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import re,pathlib
for f in pathlib.Path('.').glob('*.md'):
    for path in re.findall(r'\]\(([^)]+)\)',f.read_text()):
        if path.startswith(('http','../')):continue
        assert pathlib.Path(path.split('#')[0]).exists(),(f,path)
print('internal links, numerical archive, Lean records and tables verified')
PY
