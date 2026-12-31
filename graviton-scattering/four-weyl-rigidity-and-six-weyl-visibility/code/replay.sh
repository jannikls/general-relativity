#!/bin/bash
# Execute one suite per invocation. Leave the distributed witnesses unchanged.
set -euo pipefail
cd "$(dirname "$0")"
test "$(wc -l < SHA256SUMS)" -eq 122
shasum -a 256 -c SHA256SUMS >/dev/null
d=$(mktemp -d "${TMPDIR:-/tmp}/weyl.XXXXXXXX")
trap 'rm -rf -- "$d"' EXIT
cp -R code independent lean "$d/"
cp -R evidence "$d/expected"
cd "$d"
export PY=${PY:-python3} PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
case "${1:-}" in
 exact)
  bash code/rebuild.sh
  for f in expected/*.json expected/minors.txt expected/{casimir,counts,crossing,extra,fixed,identities,ore,ranks,verify,source_q}.log; do cmp "$f" "evidence/${f##*/}"; done
  for f in evidence/*; do cmp "$f" "expected/${f##*/}"; done
  cat evidence/{counts,verify}.log ;;
 independent)
  mv expected evidence
  "$PY" -c 'if not __debug__: raise SystemExit("disabled assertions")'
  for f in linkage blocks comparisons six halfturn quaternions; do "$PY" -u "independent/$f.py"; done ;;
 lean)
  mkdir evidence
  bash lean/run.sh >evidence/lean_run.log
  bash lean/mutate.sh
  for f in lean.log lean_run.log mutations.log changed.log changed.lean.txt; do cmp expected/"$f" evidence/"$f"; done
  cat evidence/lean_run.log
  "$PY" lean/controls.py ;;
 balls) mv expected evidence; bash code/balls.sh ;;
 determinants) mv expected evidence; bash code/determinants.sh ;;
 faults) bash code/faults.sh ;;
 *) echo 'Choose exact, independent, lean, balls, determinants or faults.' >&2; exit 2 ;;
esac
echo "PASS $1"
