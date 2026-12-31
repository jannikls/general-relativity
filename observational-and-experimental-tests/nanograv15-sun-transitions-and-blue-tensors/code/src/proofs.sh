set -eu
lean=${LEAN:-lean}
python3 -B src/proofs.py
python3 - <<'PY'
if not __debug__: raise SystemExit('Assertions required. Run without -O or PYTHONOPTIMIZE.')
from pathlib import Path
import hashlib,re
s=Path('proofs/Bounds.lean').read_text()
assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',s)
for i,(before,after) in enumerate([
    ('r < min R (min','r ≤ min R (min'),
    ('lo ≤ r ∧ r < U','lo ≤ r ∧ r ≤ U'),
    ('(hg : 900 ≤ g)','(hg : 20 ≤ g)'),
    ('G ≤ 620000','G ≤ 6200000'),
    ('(3/10-gw)','(3/10+gw)'),
    ('15/2 * y1','8 * y1'),
    ('932/1000','900/1000'),
    ('< 4/10^11','< 3/10^11')]):
    assert s.count(before)==1
    m=s.replace(before,after)
    if i==2: m=m.replace('10^10 * 900','10^10 * 20')
    name='mutant'+str(i)
    Path(name+'.lean').write_text(m)
    print(name,before,'->',after,hashlib.sha256(m.encode()).hexdigest())
PY
for m in mutant*.lean; do
  if "$lean" -DwarningAsError=true "$m" > "$m.log" 2>&1; then echo "SURVIVED $m"; exit 1; fi
  grep -m1 -E "^$m:[0-9]+:[0-9]+: error: (Tactic|unsolved goals|linarith|Type mismatch|Application type mismatch|type mismatch)" "$m.log" || { cat "$m.log"; exit 1; }
  echo "REJECTED $m"
done
