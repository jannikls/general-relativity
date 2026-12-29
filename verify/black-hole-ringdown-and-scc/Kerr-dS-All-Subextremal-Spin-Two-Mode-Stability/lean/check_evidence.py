"""Cross-check Lean sources, build, replay and axiom logs without a local Lean installation."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sys

from controls import CASES

ROOT = Path(__file__).resolve().parent
STANDARD = frozenset(('propext', 'Classical.choice', 'Quot.sound'))
GROUPS = {'GRLean': ('CheckGRLean', 33), 'KdsAll': ('CheckAxioms', 308),
          'KdsKernelSeal': ('CheckSeal', 22), 'KdsNonlinear': ('CheckNew', 26)}
REV = '58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf'
COMPILER = '6be762c4573d467cf3159beda61a8e74cc269a36'


def read(path):
    return path.read_text(encoding='utf-8')


def normalize(n):
    return n.removeprefix('_private.GRLean.Interval.0.')


def printed(line):
    m = re.fullmatch(r"'(.+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)", line)
    assert m, line
    ax = frozenset((m[2] or '').replace(',', ' ').split())
    assert ax <= STANDARD, line
    return normalize(m[1]), ax


def inventory():
    if not __debug__:
        raise RuntimeError('Run without -O')
    manifest = {}
    for line in read(ROOT / 'sources.sha256').splitlines():
        sha, path = line.split('  ')
        p = ROOT / path
        assert p.is_file() and not p.is_symlink() and p not in manifest, p
        assert hashlib.sha256(p.read_bytes()).hexdigest() == sha, path
        manifest[p] = sha
    lean = set(ROOT.glob('*.lean'))
    for lib in GROUPS:
        lean.update((ROOT / lib).rglob('*.lean'))
    assert {p for p in manifest if p.suffix == '.lean'} == lean
    mods = {'.'.join(p.relative_to(ROOT).with_suffix('').parts): p for p in lean
            if p.relative_to(ROOT).parts[0].split('.')[0] in GROUPS}
    assert len(mods) == 32
    names, imports = {}, {}
    for module, path in mods.items():
        src = read(path)
        forbidden = r'\b(sorry|sorryAx|admit|native_decide|axioms?|opaque|unsafe|extern|implemented_by|run_tac|run_cmd|elab|macro|ofReduceBool|ofReduceNat|trustCompiler|trustLevel)\b'
        assert not re.search(forbidden, src), path
        imports[module] = set(re.findall(r'^(?:public )?import (\S+)', src, re.M)) & mods.keys()
        stack = []
        for i, line in enumerate(src.splitlines(), 1):
            h = re.match(r'(namespace|section|end) (\S+)', line)
            if h:
                if h[1] == 'end':
                    assert stack.pop()[1] == h[2], (module, i)
                else:
                    stack.append(h.groups())
            decl = re.match(r'^(?:@\[simp\] )?(?:private )?(?:theorem|lemma)\s+(\S+)', line)
            if decl:
                nm = '.'.join([n for k, n in stack if k == 'namespace'] + [decl[1]])
                assert nm not in names, nm
                names[nm] = module
        assert not stack, module
    todo, seen = ['KdsNonlinear'], set()
    while todo:
        m = todo.pop()
        seen.add(m)
        todo.extend(imports[m] - seen)
    assert seen == set(mods)
    assert len(names) == 389
    for lib, (q, n) in GROUPS.items():
        asked = re.findall(r'^#print axioms (\S+)$', read(ROOT / (q + '.lean')), re.M)
        assert len(asked) == n
        assert set(asked) == {k for k, m in names.items() if m.split('.')[0] == lib}
    return mods, names


def check(logs):
    mods, names = inventory()
    def log(k):
        return read(logs / (k + '.log'))
    assert read(ROOT / 'lean-toolchain').strip() == 'leanprover/lean4:v4.37.1'
    assert 'Lean (version 4.37.1,' in log('lean') and COMPILER in log('lean')
    deps = {d['name']: d['rev'] for d in json.loads(read(ROOT/'lake-manifest.json'))['packages']}
    assert deps['mathlib'] == REV and len(deps) == 9
    assert dict(s.split() for s in log('commits').splitlines()) == deps
    assert 'Build completed successfully' in log('build')
    assert not re.search(r'error:|warning:|sorryAx', log('build') + log('replay'), re.I)
    built = re.findall(r' Built ((?:KdsAll|GRLean|KdsKernelSeal|KdsNonlinear)\S*) \(', log('build'))
    assert sorted(built) == sorted(mods), built
    assert sorted(log('replay').splitlines()) == sorted('replaying ' + m for m in mods)
    assert 'Real : Type' in log('CheckNames') and 'continuous_IccExtend_iff' in log('CheckNames')
    print('PASS Lean 4.37.1, 9 pinned dependencies, 32 module builds and 32 kernel replays')
    environment = {}
    for line in log('Everything').splitlines():
        m, key, ax = line.split('\t')
        key = normalize(key)
        used = frozenset(ax.split())
        assert key not in environment and m in mods and used <= STANDARD, line
        environment[key] = (m, used)
    graph, loaded = {}, set()
    for line in log('Dependency').splitlines():
        kind, m, *rest = line.split('\t')
        if kind == 'module':
            loaded.add(m)
            continue
        assert kind in ('thm', 'def', 'other'), line
        key, edges = rest
        name = normalize(key)
        assert name not in graph and environment[name][0] == m, name
        if name in names:
            assert kind == 'thm'
        graph[name] = {normalize(dep) for dep in edges.split()}
    assert set(graph) == set(environment) and loaded == set(mods)
    def closure(root):
        visited, todo = set(), [root]
        while todo:
            k = todo.pop()
            if k not in visited:
                visited.add(k)
                todo.extend(graph[k])
        return visited
    exclusion = closure('KdsAll.Geometry.Window.exclusion')
    assert len(exclusion & names.keys()) == 193
    for d in ('Left.expansion','Left.coeffs','Right.current_derivative','Charts.integrated_eight',
              'Charts.integrated_zero', 'Geometry.Window.bend_exists','Geometry.angular_interpolate',
              'Charts.eventNear_identity','Charts.eventFar_identity','Charts.bendF_identity',
              'Charts.bendNear_identity','Charts.bendFar_identity'):
        assert 'KdsAll.' + d in exclusion, d
    assert not any(n.startswith(('GRLean.', 'KdsAll.Cover.', 'Replay.Depth.')) for n in exclusion)
    assert 'KdsAll.Geometry.Triangle.energy_escape' not in exclusion
    assert 'KdsAll.Flux.dichotomy' not in exclusion
    assert {'KdsAll.Geometry.Window.exclusion', 'KdsNonlinear.four_corners',
            'KdsNonlinear.Inputs'} <= closure('KdsNonlinear.hpv')
    print('PASS 193 named results in the real-window proof, independent of the interval cover')
    checked = {}
    for lib, (q, n) in GROUPS.items():
        asked = re.findall(r'^#print axioms (\S+)$', read(ROOT/(q+'.lean')), re.M)
        result = [printed(s) for s in log(q).splitlines()]
        assert [key for key, _ in result] == asked
        for key, ax in result:
            assert key not in checked and (names[key], ax) == environment[key], key
            checked[key] = ax
        print(f'PASS {lib} {n} named lemmas and theorems')
    assert set(checked) == set(names) and set.union(set(), *checked.values()) == STANDARD
    print(f'PASS {len(checked)} named results in {len(environment)} loaded project constants')
    for ax, n in Counter(tuple(sorted(a)) for a in checked.values()).most_common():
        print(f'  {n} using {" ".join(ax) or "no axioms"}')
    assert printed(log('Specialization').strip())[0] == 'TestExample.specialization'
    control = log('controls').splitlines()
    assert len(control) == len(CASES) + 1 and control[0] == 'Accepted unchanged source'
    for (name, old, _), msg in zip(CASES, control[1:]):
        src = read(ROOT / 'KdsNonlinear.lean')
        assert src.count(old) == 1
        m = re.fullmatch('Rejected sign change in ' + name + r', line (\d+)', msg)
        assert m
        i = src.index('theorem '+name+' ')
        assert src.count('\n', 0, i) < int(m[1]) <= src.count('\n', 0, src.index('\ntheorem ', i)) + 1
    print('PASS specialization, unchanged control and three sign changes rejected')


if __name__ == '__main__':
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'evidence')
