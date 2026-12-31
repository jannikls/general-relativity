#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp -R src landau lean checks logs data extended evidence "$work/"
cd "$work"
cp logs/lean.log lean/replay
cp logs/extra-lean.log lean/neg
(cd lean; python3 -B leanlog.py) > formal.txt
cmp formal.txt evidence/formal.txt
cat formal.txt
for cmd in verify reject diagnostics scaling identities tower plot; do
  args=()
  if [ "$cmd" = tower ]; then args=(logs/{arm,linuxA,linuxB}/*.sum); fi
  python3 -B "checks/$cmd.py" "${args[@]}" > plain
  python3 -O "checks/$cmd.py" "${args[@]}" > optimized
  cmp plain optimized
  if [ "$cmd" = plot ]; then cmp plain data/floors.svg; else cat plain; fi
  echo "checked $cmd in both modes"
done
python3 -O extended/rows.py
python3 -O extended/crosscheck.py
python3 -O extended/angular.py
python3 -O extended/towers.py extended/*-osc.log
python3 checks/attack.py
python3 checks/invalid.py
echo 'PASS publication checks'
