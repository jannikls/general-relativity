"""Build flags and receipt validation for the power-sum calculation."""
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parents[1]
HOSTS=('studio','hetzner2','hetzner3')
def sha(b):return hashlib.sha256(b).hexdigest()
def inputs():
    return {f:(ROOT/'cert'/f).read_bytes() for f in ('gap.cpp','trials','witnesses')}
def command(h,mode):
    inc='-isystem /opt/homebrew/include -L/opt/homebrew/lib' if h=='studio' else ''
    opt='-O2 -DNDEBUG' if mode=='release' else '-O1 -g -fsanitize=address,undefined -ftrapv -fno-sanitize-recover=all'
    return f'clang++ -std=c++20 -Wall -Wextra -Werror {inc} {opt} gap.cpp -o run -lflint -lmpfr -lgmpxx -lgmp'
def validate(r,sample):
    files=inputs()
    assert set(r)==set(HOSTS)
    for h in HOSTS:
        record=r[h]
        assert record['inputs']=={p:sha(b) for p,b in files.items()}
        assert record["removed"] is True
        assert 'clang version' in record['host'] and record['flint'].startswith('FLINT 3.')
        runs={}
        for mode in ('release','san'):
            for k in (256,512):
                data=f"Arb {k}\n{record['flint']}\n".encode()+sample
                runs[f'{mode}/{k}']=[command(h,mode),sha(data)]
        assert runs==record['runs']
    print('12 matching numeric runs')
