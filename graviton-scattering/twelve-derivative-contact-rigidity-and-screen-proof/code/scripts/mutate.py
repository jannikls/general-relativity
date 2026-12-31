if not __debug__: raise SystemExit("Verification requires assertions.")
# Text generation only. Derive negations from precisely the changed propositions.
from pathlib import Path
import re,sys
src=Path(sys.argv[1],'lean/Penrose.lean').read_text()
folder=Path('scripts')
out=['import Mathlib.Tactic.Linarith']; checks=out.copy()
for row in (folder/'edits.txt').read_text().splitlines():
    name,x,y,args,count=row.split('|')
    orig=re.search(r'^theorem '+name+r' .*?(?=\n\n)',src,re.M|re.S).group()
    if orig.count(x)!=1 or not orig.endswith('by omega'): raise ValueError(name)
    edit=orig.replace(x,y)
    out.append(edit)
    params,concl=' '.join(edit.split()).split(' := by omega')[0].removeprefix('theorem '+name+' ').split(') : ',1)
    params=re.sub(r"\(([a-z]+) : (?!ℤ|ℕ)",r"(_\1 : ",params)
    args+=int(count)*' (by decide)'
    checks.append('example : ¬ (∀ '+params+'), '+concl+') := by\n  intro h\n  have bad := h '+args+'\n  revert bad\n  decide')
for f,a in [('Bad',out),('Refute',checks)]:
    (folder/(f+'.lean')).write_text('\n\n'.join(a)+'\n')
