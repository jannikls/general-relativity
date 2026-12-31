"""Lossless fixed-point import of the six tables in a JSON Lines file."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sys, json, decimal, pathlib
source=pathlib.Path(sys.argv[1])
def pack(s):
    v=decimal.Decimal(s)*10**9
    assert int(v)==v
    return str(int(v))
for i,(row,c) in enumerate(zip(source.read_text().splitlines(),['0.581','0.577','0.573','0.5675','0.5605','0.533'],strict=True)):
    d=json.loads(row)
    with open('weights/legacy%d.txt'%i,'w') as f:
        print(pack(d['j']),pack(c),pack('0.0002'),len(d['p']),file=f)
        print(*map(pack,d['x']),file=f)
        print(*map(pack,d['p']),file=f)
