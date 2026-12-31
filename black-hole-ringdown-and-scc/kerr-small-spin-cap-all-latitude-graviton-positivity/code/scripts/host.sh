set -euo pipefail
export TMPDIR="$PWD" MALLOC_ARENA_MAX=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
case "$1" in
 alphaBox) compiler=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib); libs=(-lflint); hash=(shasum -a 256);;
 betaBox|gammaBox) ulimit -v 1300000; compiler=(g++); libs=(-lflint -lgmp -lmpfr); hash=(sha256sum);;
 *) exit 2;;
esac
build(){ "${compiler[@]}" -std=c++17 -O3 -pthread "$@" "${libs[@]}"; }
run(){
 local op=$1; shift
 echo "START $b $op $* $(date -u)"
 (time "./$op" "$b" 2 "$@") >"out/$b.$op${label:-}" 2>&1 || { tail "out/$b.$op${label:-}";exit 1; }
 tail -5 "out/$b.$op${label:-}"
 echo "END $b $op $(date -u)"
}
