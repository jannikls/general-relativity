#!/usr/bin/env bash
set -euo pipefail
lean --version | tee results/version.log | grep 'version 4.37.1,'
(
 cd boundary
 sh lean/check.sh
 bash lean/mutate.sh >logs/mutations.log
 mkdir -p logs/lean/mut
 cp lean/*.audit logs/
 cp lean/mut/*.log logs/lean/mut/
 sh scripts/check_lean.sh
)
(
 cd sectors/lean
 lean -j2 Reference.lean >../logs/reference.log
 lean -j2 Audit.lean >../logs/audit.log
 if lean -j2 Break.lean >../logs/break.log; then exit 1; else test $? = 1; fi
 test "$(grep -c 'error: unsolved goals' ../logs/break.log)" = 50
)
(
 cd independent
 if lean -j2 Negative.lean >../results/negative.log; then exit 1; else test $? = 1; fi
 test "$(grep -c 'error: unsolved goals' ../results/negative.log)" = 4
)
