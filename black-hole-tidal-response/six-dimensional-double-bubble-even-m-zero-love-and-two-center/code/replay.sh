#!/usr/bin/env bash
# Run from the distribution root in a disposable copy.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
[[ -d boundary && -d sectors && -d independent ]]
case "${1:-evidence}" in
 evidence)
    python check-evidence.py
    bash negative-evidence.sh ;;
 formal)
    bash check-lean.sh ;;
 magnetic)
    case "${2:-}" in alpha|beta|gamma) label=$2 ;; *) echo 'Specify alpha, beta or gamma' >&2; exit 2 ;; esac
    python independent/galerkin.py >"results/weak_$label.log"
    (python sectors/scripts/magnetic.py 256 24 13
     python sectors/scripts/magnetic.py 512 34 17) >"sectors/logs/arb_$label.log"
    (cd boundary; for bits in 256 512; do
        python scripts/threshold.py "$bits"
        python scripts/cross.py "$bits"
     done) >"boundary/logs/$label.arb" ;;
 original)
    bash exercise.sh | tee results/status.log
    (cd boundary; python scripts/twoc.py 2534 0 >../results/pivots-0.log
     python scripts/twoc.py 2534 1 >../results/pivots-1.log
     python scripts/density.py dist >../results/density.log)
    for name in axis seeds twist polar regular sign merger pole; do
      cp "results/execution/sectors_$name.py.log" "sectors/logs/$name.log"
    done
    cp results/execution/sectors_ranks.py.log sectors/logs/ranks_1.log
    (cd sectors; python scripts/ranks.py 0 > logs/ranks_0.log
     mkdir regen
     (cd regen; python ../scripts/lean_build.py)
     cmp regen/Audit.lean lean/Audit.lean
     cmp regen/Break.lean lean/Break.lean) ;;
 independent)
    python independent/conventions.py >results/export.json
    cmp results/export.json independent/constants.json
    for name in curvature intertwine bottom separated bipolar roots rotation crossing majorants; do
      python "independent/$name.py" >"results/$name.log"
    done ;;
 regional)
    (cd boundary
     sh scripts/boxes.sh "$(command -v python)" "${2:-1}"
     python scripts/sum.py >../results/regional/bounds.log
     cp alt-*.json dist-*.json ../results/regional/) ;;
 tensor)
    case "${2:-}" in 256|512) bits=$2 ;; *) echo 'Specify 256 or 512' >&2; exit 2 ;; esac
    jobs=${3:-1}
    [[ "$jobs" =~ ^[1-9][0-9]*$ ]]
    seq 0 $((jobs-1)) | xargs -P "$jobs" -n1 sh -c 'python -u independent/three.py "$0" "$2" "$1"' "$bits" "$jobs" >"results/regions-$bits.log"
    python independent/three.py "$bits" >"results/three-$bits.log" ;;
 *) echo 'Choose evidence, formal, magnetic, original, independent, regional or tensor' >&2; exit 2 ;;
esac
