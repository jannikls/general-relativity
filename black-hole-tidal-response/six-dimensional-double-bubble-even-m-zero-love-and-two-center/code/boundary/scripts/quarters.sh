set -eu
export PY=$1
# Reserve four full boxes in dispatcher and integrate all four children of each.
mkdir job_alt_J32h_256 job_alt_J32h job_alt_J30h job_alt_J2h1
(
 for r in 'J32h 256' 'J30h 512' 'J32h 512' 'J2h1 512'; do
    set -- $r
    for s in 00 01 10 11; do echo "alt $1/$s $2"; done
 done
) | xargs -P 6 -n3 sh -c 'echo "start $1 $2 $3"; "$PY" scripts/chain.py "$1" "$2" "$3"' region
