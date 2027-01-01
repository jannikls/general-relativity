set -eu
mkdir res256 res512
export PY=$1
"$PY" -c 'import flint,platform; print("worker",platform.machine(),flint.__version__,flint.__FLINT_VERSION__)'
(
for bits in 256 512; do
  for r in T-b T+b T-a T+a T10 T11 T12 T13 outer J20 J2h0 J21 J2h1 J300 J301 J302 J30h J310 J311 J312 J31h J320 J321 J322 J32h J330 J331 J332 J33h; do
    for k in dist alt; do
      case "$k $r" in
        "alt J31h"|"alt J33h") for q in 00 01 10 11; do echo "$k $r/$q $bits"; done;;
        *) echo "$k $r $bits";;
      esac
    done
  done
done
) | xargs -P "$2" -n 3 sh -c 'echo "start $1 $2 $3"; "$PY" scripts/chain.py "$1" "$2" "$3"' region
