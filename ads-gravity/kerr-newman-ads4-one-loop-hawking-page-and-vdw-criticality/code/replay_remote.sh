#!/bin/bash
# Run from the package root. The only local work is packaging, SSH, and small file digests.
set -euo pipefail
# Verify exactly the expected entries before trusting local references or uploading code.
# Authenticate the manifest digest separately when receiving a release.
verify_seal() {
    local -a paths
    paths=(./KNAdS4OneLoop.lean ./README.md ./TECHNICAL_NOTES.md
        ./certificates/{Inspect.log,KNAdS4OneLoop.log,Mutants.lean.txt,Mutants.log,curve256.json,curve512.json,geometry.json,integrals.json,lean.json,math256.log,math512.log,operators.json,sources.json,stress256.json,stress512.json,thermo.json}
        ./common.py ./curve.py ./geometry.py ./integrals.py ./operators.py ./replay.pl
        ./replay_math.sh ./replay_remote.sh ./sources.py ./stress.py ./thermo.py)
    local f
    [[ -d certificates && ! -L certificates ]] || return 1
    for f in SHA256SUMS "${paths[@]}"; do
        [[ -f $f && ! -L $f ]] || return 1
    done
    shasum -a 256 "${paths[@]}" | cmp -s - SHA256SUMS
}
verify_seal || { echo "Package seal mismatch" >&2; exit 1; }
host=''
scratch=''
remote() {
    ssh -o BatchMode=yes -o UpdateHostKeys=no -o ConnectTimeout=12 -o ControlMaster=no -o ControlPath=none -- "$host" "$@"
}
clean_own() {
    if [[ -n $scratch && $scratch =~ ^/tmp/knads_[a-zA-Z0-9]{8}$ ]]; then
        remote "rm -rf -- '$scratch' && test ! -e '$scratch'"
        scratch=''
    fi
}
trap clean_own EXIT
open_scratch() {
    scratch=$(remote 'umask 077; exec mktemp -d /tmp/knads_XXXXXXXX')
    [[ $scratch =~ ^/tmp/knads_[a-zA-Z0-9]{8}$ ]]
}
upload_sources() {
    COPYFILE_DISABLE=1 tar -cf - "$@" | remote "umask 077; ulimit -v 1000000; cd '$scratch' && exec tar --no-same-owner -xf -"
}
compare_outputs() {
    local expected actual
    expected=$(cd certificates && shasum -a 256 "$@")
    actual=$(remote "ulimit -v 1000000; cd '$scratch' && exec sha256sum $*")
    if [[ $expected != "$actual" ]]; then
        printf 'Mismatch on %s\nexpected\n%s\nactual\n%s\n' "$host" "$expected" "$actual" >&2
        return 1
    fi
    echo "$host replay files match"
}
mode=$1
case "$mode" in
    verify) echo "30 manifest entries verified"; exit 0 ;;
    math|sources|lean) ;;
    *) echo "Use verify, math, sources or lean" >&2; exit 2 ;;
esac
if [[ $mode == math || $mode == sources ]]; then
    bin=$3
    [[ $bin =~ ^/[-a-zA-Z0-9_./]+$ ]] || exit 2
    host=$2
    if [[ $mode == sources ]]; then
        open_scratch
        upload_sources common.py sources.py
        remote "ulimit -v 1000000; cd '$scratch' && export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 && exec '$bin/python' -B sources.py"
        compare_outputs sources.json
        clean_own
        exit 0
    fi
    for bits in 256 512; do
    if [[ $bits == 512 ]]; then host=$4; fi
    open_scratch
    upload_sources common.py geometry.py operators.py integrals.py thermo.py curve.py stress.py replay_math.sh
    remote "cd '$scratch' && export PATH=$bin:\$PATH && exec bash replay_math.sh $bits"
    compare_outputs geometry.json operators.json integrals.json thermo.json "curve$bits.json" "stress$bits.json"
    clean_own
    done
    exit 0
fi
host=$2
pkgdir=$3
[[ $pkgdir =~ ^/[-a-zA-Z0-9_./]+$ ]] || exit 2
open_scratch
upload_sources KNAdS4OneLoop.lean replay.pl
remote "cd '$scratch' && exec bash -s -- '$pkgdir'" <<'LEAN_ENV'
set -eu
pkg="$1"
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
export LEAN_PATH="$(printf '%s:' "$pkg"/*/.lake/build/lib/lean)"
export MATHLIB_COMMIT="$(git -C "$pkg/mathlib" rev-parse HEAD)"
test "$MATHLIB_COMMIT" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
exec perl replay.pl
LEAN_ENV
remote "cd '$scratch' && exec mv Mutants.lean Mutants.lean.txt"
compare_outputs lean.json KNAdS4OneLoop.log Inspect.log Mutants.lean.txt Mutants.log
clean_own
