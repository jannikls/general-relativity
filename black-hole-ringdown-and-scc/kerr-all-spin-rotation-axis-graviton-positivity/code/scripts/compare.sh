#!/bin/bash
set -euo pipefail
bash src/package.sh
python3 scripts/panels.py | tee results/panels.log
grep -q 'PASS all component comparisons' results/panels.log
