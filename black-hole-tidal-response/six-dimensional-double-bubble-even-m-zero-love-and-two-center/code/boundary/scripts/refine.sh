set -eu
ulimit -v 90000
export PY=$1
mkdir job_alt_J32h job_alt_J30h job_alt_J2h1
(
 for r in J32h J2h1 J30h; do
    for s in 00 01 10 11; do echo "alt $r/$s 512"; done
 done
) | xargs -P 2 -n3 sh -c 'echo "start $1 $2 $3"; "$PY" scripts/chain.py "$1" "$2" "$3"' region
