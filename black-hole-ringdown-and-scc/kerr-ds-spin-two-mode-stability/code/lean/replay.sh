#!/usr/bin/env bash
# Start with a new checkout and Elan on PATH. Only dependencies may use a cache.
set -euo pipefail
cd "$(dirname "$0")"
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-3}"
test ! -e .lake
mkdir -p results
sha256sum --quiet -c sources.sha256
lean --version | tee results/lean.log
lake --version | tee -a results/lean.log
lake exe cache get > cache.log 2>&1 || { tail -c 1000 cache.log; exit 1; }
python3 - <<'PY' | tee results/commits.log
import json,subprocess
for p in json.load(open('lake-manifest.json'))['packages']:
    repo = ['git', '-C', '.lake/packages/'+p['name']]
    rev = subprocess.check_output(repo+['rev-parse','HEAD'],text=True).strip()
    if rev != p['rev'] or subprocess.check_output(repo+['status','--porcelain']):
        raise SystemExit('Dependency mismatch in '+p['name'])
    print(p['name'], rev)
PY
test ! -e .lake/build/lib/lean/KdsAll.olean
test ! -e .lake/build/lib/lean/KdsNonlinear.olean
lake build 2>&1 | tee results/build.log
lake env leanchecker --verbose KdsNonlinear KdsKernelSeal KdsAll GRLean 2>&1 | tee results/replay.log
for f in CheckNames CheckGRLean CheckAxioms CheckSeal CheckNew Everything Dependency Specialization; do
    lake env lean "$f.lean" > "results/$f.log" || { cat "results/$f.log"; exit 1; }
done
sha256sum --quiet -c sources.sha256
python3 -B controls.py | tee results/controls.log
python3 -B check_evidence.py results
