#!/usr/bin/env bash
# Set PACKAGES to the absolute path of a built Mathlib package collection.
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH"
export LEAN_PATH="$PWD"
for p in "${PACKAGES:?set PACKAGES to the built package directory}"/*; do
  export LEAN_PATH="$LEAN_PATH:$p/.lake/build/lib/lean"
done
mkdir -p proof
lean --version | tee proof/version.log
grep -q 'version 4.37.1,' proof/version.log
units=(Mesh Spectral Price Sharp)
for f in "${units[@]}"; do
  lean -o "$f.olean" "$f.lean" > "proof/$f.log" 2>&1 || { cat "proof/$f.log"; exit 1; }
  test ! -s "proof/$f.log" || { cat "proof/$f.log"; exit 1; }
  echo "checked $f" | tee -a proof/build.log
done
{
  echo 'import Sharp'
  awk '/^theorem /{print "#print axioms Ghost." $2}' Mesh.lean Spectral.lean Price.lean Sharp.lean
} > Trust.lean
lean Trust.lean > proof/axioms.log
test "$(grep -c '^#print axioms' Trust.lean)" = "$(grep -c 'depends on axioms' proof/axioms.log)"
if grep -vE "depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]$" proof/axioms.log; then exit 1; fi
if grep -nwE 'sorry|admit|axiom|unsafe|native_decide' Mesh.lean Spectral.lean Price.lean Sharp.lean; then exit 1; fi
wc -l proof/axioms.log
mutate(){
  local id=$1 file=$2 name=$3 before=$4 after=$5
  awk -v t="$name" -v src="$before" -v dst="$after" '
   /^theorem /{on=($2==t)}
   on && !done && index($0,src) {i=index($0,src);$0=substr($0,1,i-1) dst substr($0,i+length(src));done=1}
   {print}
   END{if(!done)exit 3}' "$file.lean" > "Mut$id.lean" || return 1
  if lean "Mut$id.lean" > "proof/$id.log" 2>&1; then echo "SURVIVED $id"; return 1; fi
  grep -q 'error' "proof/$id.log" || return 1
  if grep -Ei 'unknown identifier|timeout|unknown module|unexpected token|failed to synthesize|maximum heartbeats' "proof/$id.log"; then return 1; fi
  printf '%s\t%s\t%s\t%s\t%s\tREJECTED\n' "$id" "$file" "$name" "$before" "$after" > "$id.row"
}
jobs_list=()
while IFS='|' read -r id file name before after; do
  mutate "$id" "$file" "$name" "$before" "$after" &
  jobs_list+=($!)
  if (( ${#jobs_list[@]} == 4 )); then
    for pid in "${jobs_list[@]}"; do wait "$pid"; done
    jobs_list=()
  fi
done < mutations.txt
for pid in "${jobs_list[@]}"; do wait "$pid"; done
cat *.row > proof/mutations.tsv
test "$(wc -l < mutations.txt)" = "$(wc -l < proof/mutations.tsv)"
cat proof/mutations.tsv
