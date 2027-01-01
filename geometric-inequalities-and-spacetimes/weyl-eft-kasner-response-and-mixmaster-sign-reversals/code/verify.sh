#!/usr/bin/env bash
# Run from the unpacked distribution root. No products go into the distribution.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 FLINT_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=$PWD
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS; else shasum -a 256 -c SHA256SUMS; fi
for mode in normal -O -OO; do
    flag=()
    if [ "$mode" != normal ]; then flag=("$mode"); fi
    python3 -B "${flag[@]}" src/verify.py
done
if [ "${1:-}" = "" ]; then exit; fi
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
case "$1" in
    lean) cp -r lean "$work/lean"; cd "$work/lean"; bash isolated.sh; exit ;;
    algebra|full) ;;
    *) echo 'Usage: bash verify.sh [algebra|full|lean]' >&2; exit 2 ;;
esac
for job in cartan geometry independent overlap roots; do
    python3 -B "checks/$job.py" >"$work/$job.log"
    cmp "$work/$job.log" "evidence/$job.log"
    echo "PASS $job"
done
cp -r . "$work/candidate"
cd "$work"
for mode in normal -O -OO; do
    flag=()
    if [ "$mode" != normal ]; then flag=("$mode"); fi
    mkdir "run$mode"; cd "run$mode"
    cp -r ../candidate/src .
    for job in symbolic tensor_identity forces signs balls turn_balls; do
        python3 -B "${flag[@]}" "src/$job.py" > "$job.log"
        case "$job" in
            balls) ref=linux-a-balls ;;
            turn_balls) ref=linux-a-turn-balls ;;
            tensor_identity) ref=tensor ;;
            *) ref=$job ;;
        esac
        cmp "$job.log" "$root/evidence/$ref.log"
    done
    for f in walls.json forces.json; do cmp "$f" "$root/evidence/$f"; done
    echo "PASS $mode algebra and point checks"
    if [ "$1" = full ]; then
        c++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -fPIC -shared src/ix.cpp -o ix.so
        for job in integrate compare turn raw_turn figure; do
            python3 -B "${flag[@]}" "src/$job.py" > "$job.log"
        done
        { c++ --version | head -1; cat integrate.log compare.log; } > ode.log
        cmp ode.log "$root/evidence/linux-a/ode.log"
        cmp turn.log "$root/evidence/linux-a/turn.log"
        cmp raw_turn.log "$root/evidence/linux-a/events.log"
        test ! -s figure.log
        for f in *.csv; do cmp "$f" "$root/evidence/linux-a/$f"; done
        cmp turn.svg "$root/evidence/turn.svg"
        (cd "$root"; python3 -B "${flag[@]}" src/crosshost.py > "$work/comparison")
        cmp "$work/comparison" "$root/evidence/crosshost.log"
        echo "PASS $mode trajectories and logs"
    fi
    cd ..
done
if [ "$1" = full ]; then
    mv runnormal replay
    python3 -B candidate/checks/negative.py
    for mode in normal -O -OO; do
        flag=()
        if [ "$mode" != normal ]; then flag=("$mode"); fi
        python3 -B "${flag[@]}" candidate/checks/sweep.py
    done
fi
echo PASS
