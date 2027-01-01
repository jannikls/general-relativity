#!/bin/bash
# Execute from this directory on formal. No Lake builds.
set -euo pipefail
python3 -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
mkdir -p ../logs ../certificates
source env.sh | tee ../logs/lean-version.log
source env.sh > /dev/null
generated=$(mktemp -d ./regenerated.XXXXXXXX)
trap 'rm -rf -- "$generated"' EXIT
(cd "$generated" && python3 ../generate.py ../../certificates/density-alpha.json)
for file in Series.lean cases.json; do
    if test -f "$file"; then cmp "$file" "$generated/$file"; else cp "$generated/$file" "$file"; fi
done
if grep -Enw 'sorry|admit|axiom|native_decide|unsafe|implemented_by' Laws.lean Implications.lean Series.lean; then exit 1; fi
for f in Laws Implications Series; do
    "$lean" -j2 -o "$f.olean" "$f.lean" > "../logs/$f.log" 2>&1 || { head -c 2600 "../logs/$f.log"; exit 1; }
    if test -s "../logs/$f.log"; then head -c 2000 "../logs/$f.log"; exit 1; fi
    echo "$f.lean exit=0" > "../logs/$f.log"
done
echo 'import Series' > Inventory.lean
echo 'import Implications' >> Inventory.lean
awk '/^theorem /{print "#print axioms KerrHeat."$2}' Laws.lean Implications.lean Series.lean >> Inventory.lean
"$lean" -j2 Inventory.lean > ../logs/axioms.log
python3 - <<'PY'
from pathlib import Path
import re, json
from collections import Counter
sources={k:re.findall(r"^theorem (\w+)",Path(k+'.lean').read_text(),re.M) for k in ['Laws','Implications','Series']}
names=sum(sources.values(),[])
lines=Path('../logs/axioms.log').read_text().splitlines()
assert {k:len(v) for k,v in sources.items()}=={'Laws':72,'Implications':25,'Series':63}
assert len(set(names))==len(names)==len(lines)==160
counts=Counter()
for name,line in zip(names,lines):
    assert line.startswith("'KerrHeat."+name+"' "),line
    if name.endswith(('_p','_q')) and name in sources['Series']:
        assert line==f"'KerrHeat.{name}' does not depend on any axioms"
        continue
    assert line==f"'KerrHeat.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
    a=line.split('depends on axioms: [')[1].rstrip(']').split(', ')
    assert set(a)<={'propext','Quot.sound','Classical.choice'}
    counts.update(a)
summary=dict(host='formal',version=Path('../logs/lean-version.log').read_text().strip(),theorems=len(names),
             files={k:len(v) for k,v in sources.items()},axiom_counts=counts,sorry=0)
print(summary)
Path('../certificates/lean.json').write_text(json.dumps(summary,indent=2)+'\n')
PY
if [[ "${1:-}" != --skip-mutations ]]; then python3 mutate.py; fi
