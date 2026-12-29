"""Recompute the angular certificates and symbolic transcript in temporary storage."""
from argparse import ArgumentParser
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
           GRPROOF_LOCAL_MAX_THREADS='2')


def run(*args, stdin=b''):
    return subprocess.run(args, cwd=HERE, input=stdin, env=ENV,
                          check=True, stdout=subprocess.PIPE).stdout


def compare(name, output):
    if output != (DATA / name).read_bytes():
        raise ValueError(f'{name} differs from regenerated output')
    print(f'{name} reproduced', flush=True)


def angular(work, instrumented):
    # The split calculation uses the same class and function definitions.
    definitions, marker, _ = (HERE / 'cert.cpp').read_text().partition('\nint main(')
    if not marker:
        raise ValueError('missing certificate entry point')
    (work / 'functions.hpp').write_text(definitions + '\n')
    flags = ['-O2']
    if instrumented:
        flags = ['-O1', '-fsanitize=address,undefined', '-ftrapv',
                 '-fno-sanitize-recover=all', '-fno-omit-frame-pointer', '-no-pie']
    for src in ('cert', 'split'):
        run('g++', '-std=c++20', *flags, '-iquote', work, '-iquote', HERE,
            src + '.cpp', '-o', work / src, '-lflint', '-lmpfr', '-lgmp')
    compare('proof.txt', run(work / 'cert', stdin=(DATA / 'witness.txt').read_bytes()))
    pairs = [(m, l) for m in (0, 2) for l in (8, 16, 32, 64, 96)]
    pairs.extend((l, l) for l in (8, 12, 16, 24, 32, 48, 64))
    pairs.sort(key=lambda pair: '%d-%d.txt' % pair)
    compare('extra.txt', b''.join(run(work / 'cert', str(m), str(l)) for m, l in pairs))
    compare('split.txt', run(work / 'split'))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['angular', 'sanitize', 'symbolic', 'all'])
    args = parser.parse_args()
    if args.stage in ('angular', 'sanitize', 'all'):
        with TemporaryDirectory() as work:
            for stage in ('angular', 'sanitize'):
                if args.stage in (stage, 'all'):
                    print(stage, flush=True)
                    angular(Path(work), stage == 'sanitize')
    if args.stage in ('symbolic', 'all'):
        compare('identities.txt', run(sys.executable, '-B', 'geometry.py') +
                run(sys.executable, '-B', 'identity.py'))
    subprocess.run([sys.executable, '-B', '-I', 'verify.py'], cwd=HERE, env=ENV, check=True)
