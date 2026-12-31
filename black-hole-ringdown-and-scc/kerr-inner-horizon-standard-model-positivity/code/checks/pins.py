"""Verify the digest of an external SHA256SUMS file with a specified role."""
from pathlib import Path
import hashlib,sys,re
if not __debug__:raise SystemExit('Enable Python assertions')
pairs=[s.split() for s in Path('records/manifest-pins.txt').read_text().splitlines()]
pins={name:value for value,name in pairs}
assert len(pairs)==len(pins)==len(set(pins.values()))==7
assert all(re.fullmatch('[0-9a-f]{64}',s) for s in pins.values())
assert pins['union']=='914bdee34c4960ca690c5856a315d82f31799872c36476579270488353e82895'
if len(sys.argv)>1:
    role,path=sys.argv[1:]
    if hashlib.sha256(Path(path).read_bytes()).hexdigest()!=pins[role]:
        raise SystemExit('Unexpected external manifest')
    print(role,'external digest verified')
else:
    print('Seven manifest identifiers present. The external archives are separate.')
