"""Check an unchanged control, then require three mathematical failures at their target theorems."""
import re
import subprocess
import tempfile
from pathlib import Path

CASES = (
    ('disk_det', '4*H*a₀, -2*m*(H*a₀^2-1)', '4*H*a₀, 2*m*(H*a₀^2-1)'),
    ('radial_correction', 'l g).det+144*m^2*ω^2', 'l g).det-144*m^2*ω^2'),
    ('lift_nonzero', '⟨w - ((Complex.I*σ)^j)⁻¹ • z', '⟨w + ((Complex.I*σ)^j)⁻¹ • z'),
)


def check():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    src = Path('KdsNonlinear.lean').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(dir='.', prefix='SignCheck') as directory:
        trial = Path(directory) / 'Trial.lean'
        for name, old, new in (('baseline', None, None), *CASES):
            assert not old or src.count(old) == 1
            trial.write_text(src if old is None else src.replace(old, new), encoding='utf-8')
            job = subprocess.run(['lake', 'env', 'lean', str(trial)], text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if old is None:
                assert job.returncode == 0 and not job.stdout.strip(), job.stdout
                print('Accepted unchanged source', flush=True)
                continue
            begin = src.index('theorem '+name+' ')
            lo = src.count('\n', 0, begin) + 1
            hi = src.count('\n', 0, src.index('\ntheorem ', begin)) + 1
            errors = re.findall(r'Trial\.lean:(\d+):\d+: error: (.+)', job.stdout)
            acceptable = ('unsolved goals', 'failed', 'Type mismatch')
            hits = [int(i) for i, msg in errors if lo <= int(i) <= hi and any(a in msg for a in acceptable)]
            assert job.returncode == 1 and hits, job.stdout
            assert not re.search(r'out of memory|heartbeat|timeout|unknown module|stack overflow',
                                 job.stdout, re.I), job.stdout
            print(f'Rejected sign change in {name}, line {hits[0]}', flush=True)
    assert src == Path('KdsNonlinear.lean').read_text(encoding='utf-8')


if __name__ == '__main__':
    check()
