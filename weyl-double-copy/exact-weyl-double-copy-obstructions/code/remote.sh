#!/bin/bash
# Launch only over SSH. The optional argument selects an installed toolchain.
set -euo pipefail
cd "$(dirname "$0")"
job=${1:?expected exact, extended, values, lean, negative or arb}
host=${2:?expected SSH destination}
tool=${3:--}
[[ $host != -* && $tool =~ ^[a-zA-Z0-9._/-]+$ ]] || exit 2
case "$job" in
  values) files=(publication/values.py publication/numbers.tsv publication/numbers.json figures/waves-body.tex figures/collision-body.tex manuscript.pdf manuscript.tex logs lean/Weyl.lean src/balls.cpp src/coeffs.h);;
  negative) files=(src/balls.cpp src/coeffs.h src/negative.sh);;
  arb) files=(src/balls.cpp src/coeffs.h src/interval.sh);;
  lean) files=(lean/Weyl.lean lean/verify.sh);;
  exact) files=(src logs lean/Weyl.lean);;
  extended) files=(independent src);;
  *) exit 2;;
esac
COPYFILE_DISABLE=1 tar --format=ustar -cf - "${files[@]}" |
ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UpdateHostKeys=no -o ControlMaster=no -o ControlPath=none "$host" "
  set -eu
  work=\$(TMPDIR=/tmp mktemp -d)
  cleanup(){ cd /; rm -rf -- \"\$work\"; test ! -e \"\$work\"; echo 'scratch removed and checked'; }
  trap cleanup EXIT
  trap 'exit 1' HUP TERM INT
  export TMPDIR=\"\$work\" SYMPY_GROUND_TYPES=python OPENBLAS_NUM_THREADS=1
  cd \"\$work\"
  ulimit -c 0
  tar -xf -
  case '$job' in
    negative) bash src/negative.sh 2>&1;;
    arb) bash src/interval.sh 2>&1;;
    lean) bash lean/verify.sh '$tool';;
    exact|extended|values)
      py='$tool'
      if test \"\$py\" = -; then py=python3; fi
      if test '$job' = values; then
        \"\$py\" -B publication/values.py
      elif test '$job' = exact; then
        \"\$py\" -B src/replay.py
      else
        for task in spinor metric flow kp wave mutations; do
          echo \"== \$task ==\"
          \"\$py\" -B independent/\$task.py
        done
        bash src/controls.sh \"\$py\"
      fi;;
  esac"
