set -eu
export LEAN_PATH="$PWD:$PWD/A/lean:$PWD/B/lean"
for dir in "$MATHLIB_PACKAGES"/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$dir"; done
files=(A/lean/{Vacuum,Rods,Spectrum,Shooting}.lean B/lean/{MB,Families,Bubble,Orbit,Lift,Refine,Bridge,Maps,Fields,GRS}.lean)
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by|extern|sorryAx)\b' "${files[@]}"; then exit 1; fi
awk '/^namespace /{ns=$2} /^theorem /{print ns "." $2}' "${files[@]}" >names
test "$(sort -u names|wc -l)" = 270
cat >Combined.lean <<'LEAN'
import Rods
import Shooting
import GRS
open Lean
partial def plain : Expr → Expr
  | .mdata _ e => plain e
  | .app f x => .app (plain f) (plain x)
  | .lam n t v b => .lam n (plain t) (plain v) b
  | .forallE n t v b => .forallE n (plain t) (plain v) b
  | .letE n t v b a => .letE n (plain t) (plain v) (plain b) a
  | .proj n i e => .proj n i (plain e)
  | e => e
set_option maxHeartbeats 10000000 in
run_cmd do
  let env ← getEnv
  let mut seen : Array (Name × Expr) := #[]
  let mut stripped : Array (Name × Expr) := #[]
  let mut count := 0
  for s in (← IO.FS.lines "names") do
    let n := s.toName
    let some (.thmInfo info) := env.find? n | throwError "missing {n}"
    let e := info.type
    let k := plain e
    if let some prev := seen.find? (fun p => Expr.eqv p.2 e) then
      IO.println s!"DUP {prev.1} {n}"
    else
      seen := seen.push (n,e)
    if let some prev := stripped.find? (fun p => Expr.eqv p.2 k) then
      IO.println s!"PLAIN_DUP {prev.1} {n}"
    else
      stripped := stripped.push (n,k)
    count := count + 1
    if count == 120 || count == 270 then
      IO.println s!"COUNTS {count} distinct {seen.size} stripped {stripped.size}"
LEAN
awk '{print "#print axioms " $1}' names >>Combined.lean
lean -j2 Combined.lean >joint.log 2>&1 || { head -30 joint.log; exit 1; }
grep -E 'COUNTS|DUP' joint.log
grep -c 'depend.*axioms' joint.log
echo 'import Control' >Extra.lean
awk '/^namespace /{ns=$2} /^theorem /{print "#print axioms " ns "." $2}' B/lean/Control.lean >>Extra.lean
lean -j2 Extra.lean >extra.log
grep -c 'depend.*axioms' extra.log
test "$(wc -l <names)" -eq 270
grep -qx 'COUNTS 120 distinct 120 stripped 120' joint.log
grep -qx 'COUNTS 270 distinct 270 stripped 270' joint.log
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' joint.log)" = 270
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' extra.log)" = 57
echo 'PASS joint declaration counts, expression comparison and axiom lists'
