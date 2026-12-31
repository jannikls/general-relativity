#!/bin/bash
set -eu
lean --version | grep 'version 4.37.1'
sha256sum Closure.lean
grep -Ec '^theorem ' Closure.lean
if grep -En 'sorry|admit|^axiom |unsafe|native_decide' Closure.lean; then exit 1; fi
lean -j2 Closure.lean > baseline.log || { cat baseline.log; exit 1; }
cat baseline.log
test "$(grep -c "^'Curved\." baseline.log)" = "$(grep -c '^theorem ' Closure.lean)"
if grep -E 'sorryAx|warning:|error:' baseline.log; then exit 1; fi
echo "baseline accepted"

mutate() {
  local name=$1 edit=$2 file="mut_$1.lean"
  sed "/^theorem $name /,/^$/s|$edit|" Closure.lean > "$file"
  test "$(diff -U0 Closure.lean "$file" | grep -c '^+[^+]')" -eq 1
  local line
  line=$(diff -U0 Closure.lean "$file" | awk '/^@@/{split($3,a,",");print a[1]+0}')
  if lean -j2 "$file" > "$name.log" 2>&1; then echo "SURVIVED $name"; exit 1; fi
  local end
  end=$(awk -v n="$line" 'NR>n && /^$/ {print NR;exit}' "$file")
  echo "REJECTED $name   $edit"
  awk -F: -v lo="$line" -v hi="$end" '/: error/ && $2>=lo && $2<hi {print;ok=1;exit} END{if(!ok)exit 1}' "$name.log"
}
# Independent compiler invocations, one edit per file.
mutate curvatureDefect 'dw=P|dw= -P'
mutate eliminateDerivative 'h-3\*O\*s|h-4*O*s'
mutate splitVelocity 'v=2\*O\*e|v=3*O*e'
mutate ricciDifference '4\*R\*v\*e=0|5*R*v*e=0'
mutate movingEnd '3\*P= -8|3*P= -7'
mutate twistEnd '2\*O\*R=0|3*O*R=0'
mutate polyDiff 'x+y+6|x+y+5'
mutate conjugateCube 'x+y+4=0|x+y+3=0'
mutate radialC 'h=(1-a)|h=(1+a)'
mutate realComm 'z= -1|z= -2'
mutate waveDetLeft 'A= -w|A= w'
mutate pureEnd '3\*t\*a+v|3*t*a+2*v'
echo '12 independent mutants rejected'

