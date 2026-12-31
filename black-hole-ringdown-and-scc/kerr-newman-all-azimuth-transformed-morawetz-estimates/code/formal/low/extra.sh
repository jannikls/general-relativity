set -euo pipefail
python3 - <<'PY'
from pathlib import Path
import re
def demand(ok,detail):
    if not ok: raise RuntimeError(detail)
src=Path('Certificate.lean').read_text()
names=re.findall('^theorem (\\w+)',src,re.M)
demand(len(set(names))==len(names)==105,'theorem count')
demand(not re.search(r'\b(axiom|admit|sorry|unsafe|native_decide|sorryAx)\b',src),'placeholder')
audit=Path('audit.log').read_text()
demand(audit.splitlines()[2:]==[f"\x27KN.{n}\x27 depends on axioms: [propext, Classical.choice, Quot.sound]" for n in names],'axioms mismatch')
demand(not re.search('sorry|warning:|error:',Path('counterexamples.log').read_text()),'witness error')
print('Exact bijection of named theorems to 105 standard axiom lists')
edits=[
('farMixed','Z^2*W/2 :=','Z^2*z*W/2 :='),
('threeQuarters','/(3*M)','/(4*M)'),
('farShare','u/2+b','u/3+b'),
('staticCoercivity','W/1000000 ≤ B+','W/1000 ≤ B+'),
('omegaCover','d ≤ A+L*w+C*w^2','d+1 ≤ A+L*w+C*w^2'),
('tailODE','w+s*x))','w+2*s*x))'),
('centerMargin','3/40','1/10'),
('levelGap','(l^2-4)*','(l^2-3)*')]
expected=[]
for name,old,new in edits:
    off=src.index('theorem '+name+' ')
    end=src.index(':= by',off)+5
    demand(src[off:end].count(old)==1,name)
    print(name,old,'=>',new)
    expected.append((src.count('\n',0,off)+1,src.count('\n',0,src.index('\n\n',end))+1))
    src=src[:off]+src[off:end].replace(old,new)+src[end:]
Path('Attacked.lean').write_text(src)
Path('blocks').write_text(str(expected))
PY
if bash check.sh Attacked.lean > attacks.log 2>&1; then exit 7; fi
cat attacks.log
python3 - <<'PY'
from pathlib import Path
import ast,re
rows=ast.literal_eval(Path('blocks').read_text())
err=[int(x) for x in re.findall(r'^Attacked.lean:(\d+):\d+: error:',Path('attacks.log').read_text(),re.M)]
if not all(any(a<=e<=b for e in err) for a,b in rows) or any(not any(a<=e<=b for a,b in rows) for e in err): raise ValueError((rows,err))
print('All 8 target blocks rejected, no errors outside those blocks',rows)
PY
bash check.sh Witnesses.lean
set -euo pipefail
mkdir invalid
cp *.sh edits.tsv generate.awk Certificate.lean invalid/
cd invalid
# A declaration outside edits.tsv. This changes neither theorem count nor mutation set.
sed -i '/^theorem kinkZero /s/:= by.*/:= by sorry/' Certificate.lean
grep '^theorem kinkZero ' Certificate.lean
if bash verify.sh; then exit 6; fi
grep -E 'sorryAx|declaration uses .sorry.' audit.log
echo 'Live sorry test rejected'
