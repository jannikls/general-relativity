"""Reproduce the Lean declaration inventory or check a saved replay offline."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
MODULES = [ROOT / 'Rotscc.lean', *sorted((ROOT / 'Rotscc').glob('*.lean'))]
CONFIG = [ROOT / f for f in ('lean-toolchain', 'lakefile.toml', 'lake-manifest.json')]
INPUTS = CONFIG + MODULES
if (ROOT / 'export.py').is_file():
    INPUTS.append(ROOT / 'export.py')
PINS = json.loads((ROOT / 'lake-manifest.json').read_text())['packages']
AXIOMS = {'propext', 'Classical.choice', 'Quot.sound'}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def inventory():
    names = []
    for path in MODULES:
        source = path.read_text()
        require(not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe|sorryAx)\b', source),
                f'unapproved proof token in {path.name}')
        names.extend('Rotscc.' + name for name in re.findall(r'^theorem (\S+)', source, re.M))
    count = 85 if (ROOT / 'Rotscc' / 'Gravity.lean').is_file() else 52
    require(len(set(names)) == len(names) == count, 'unexpected theorem inventory')
    return names


def check_axioms(data, names):
    results = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", data, re.M)
    require(sorted(n for n, _ in results) == sorted(names), 'theorem inventory mismatch')
    for n, deps in results:
        require({a.strip() for a in deps.split(',')} == AXIOMS, f'axiom mismatch in {n}')


def stamps():
    return [hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(ROOT).as_posix()
            for p in INPUTS]


def check_log(path):
    names = inventory()
    data = path.read_text()
    lines = data.splitlines()
    actual = [line for line in lines if re.fullmatch(r'[0-9a-f]{64}  .+', line)]
    require(sorted(actual) == sorted(stamps()), 'replay source mismatch')
    for pin in PINS:
        require(f"Dependency {pin['name']} {pin['rev']}" in lines, 'wrong dependency')
    require('Lean (version 4.37.1,' in data and 'Build completed successfully' in data,
            'missing Lean build')
    for module in MODULES:
        name = '.'.join(module.relative_to(ROOT).with_suffix('').parts)
        require('replaying ' + name in lines, 'missing replay of ' + name)
    for marker in ('PASS project modules', 'replaying Rotscc with --fresh',
                   'PASS fresh kernel replay', 'PASS source stability',
                   f'PASS {len(names)} authored theorems with standard axioms only'):
        require(lines.count(marker) == 1, 'missing or repeated marker ' + marker)
    check_axioms(data, names)
    print(f'PASS recorded replay, source digests and {len(names)} theorem axiom lists')


def dependencies():
    for pin in PINS:
        base = ROOT / '.lake' / 'packages' / pin['name']
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=base, text=True)
        require(commit.strip() == pin['rev'], f"wrong revision of {pin['name']}")
        subprocess.run(['git', 'diff', '--exit-code', 'HEAD'], cwd=base, check=True)
        print('Dependency', pin['name'], pin['rev'])


def print_axioms():
    names = inventory()
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        path = Path(temp) / 'Axioms.lean'
        path.write_text('import Rotscc\n' + ''.join('#print axioms ' + n + '\n' for n in names))
        data = subprocess.check_output(['lake', 'env', 'lean', str(path.relative_to(ROOT))],
                                       cwd=ROOT, text=True)
    check_axioms(data, names)
    print(data, end='')
    print(f'PASS {len(names)} authored theorems with standard axioms only')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check-log', nargs='?', const=ROOT.parent / 'lean.log', type=Path)
    mode.add_argument('--axioms', action='store_true')
    mode.add_argument('--dependencies', action='store_true')
    mode.add_argument('--digests', action='store_true')
    args = parser.parse_args()
    if args.check_log:
        check_log(args.check_log)
    elif args.axioms:
        print_axioms()
    elif args.dependencies:
        dependencies()
    else:
        print(*stamps(), sep='\n')
