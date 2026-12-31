"""Alter one field at a time in memory and require the receipt reader to reject it."""
from pathlib import Path
from unittest.mock import patch
from contextlib import redirect_stdout
import io,re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import verify
assert __debug__
def altered(label,path,old,new,verify_fn):
    original=Path.read_text
    path=Path(path)
    text=original(path)
    assert old!=new and old in text
    def load(p,*a,**kw):
        if p==path:return text.replace(old,new,1)
        return original(p,*a,**kw)
    with patch.object(Path,'read_text',load),redirect_stdout(io.StringIO()):
        try:verify_fn()
        except (AssertionError,TypeError,ValueError,KeyError,AttributeError):pass
        else:raise RuntimeError('Accepted alteration '+label)
    print('REJECT',label)
numeric='records/platform2.txt'
proof='records/proofs.txt'
verify.numerical()
verify.proofs()
for test,x,y in [
    ('missing precision','END sanitize 512','END sanitize 256'),
    ('duplicate build','BEGIN release 256','BEGIN sanitize 256'),
    ('wrong digest','  block/soft.cpp','  block/arb.cpp'),
    ('oversized memory report','peak_rss_bytes ','peak_rss_bytes 99'),
    ('lost negative control','REJECT normalization','ACCEPT normalization'),
    ('wrong sign','soft.SU2.mean\t[-0.','soft.SU2.mean\t[0.'),
    ('wide radius',re.search(r'soft.SU3.upper\t(.*)',Path(numeric).read_text())[1],'[0 +/- 9]')]:
    altered(test,numeric,x,y,verify.numerical)
for test,x,y in [
    ('axiom list','Classical.choice','BadAssumption'),
    ('accepted mutation','REJECT seam','ACCEPT seam'),
    ('altered proof input','REJECT path ','REJECT path 0')]:
    altered(test,proof,x,y,verify.proofs)
print('All ten in-memory changes rejected')

