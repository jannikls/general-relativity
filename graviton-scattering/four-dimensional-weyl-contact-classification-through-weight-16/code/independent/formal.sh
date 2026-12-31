set -euo pipefail
L=${LEAN:-lean}
"$L" --version | grep 'version 4.37.1,'
lean_check(){ "$L" -j2 -DwarningAsError=true "$@"; }
negative(){
  local s=0
  lean_check "$1" > diag 2>&1 || s=$?
  test "$s" = 1 || { cat diag; exit 1; }
  awk '/^example /{print NR}' "$1" > wanted
  awk -F: '/: error:/{print $2}' diag > got
  cmp wanted got || { head -30 diag; exit 1; }
  test "$(wc -l < got)" = "$2"
  test "$(grep -c '^is false$' diag)" = "$2"
  echo "$1 false at every expected line ($2)"
}
check_names(){
 local ns=$1 n=$2
 shift 2
 awk -v ns="$ns" '/^theorem /{print ns "." $2}' "$@" > names
 test "$(sort -u names | wc -l)" = "$n"
 awk '{print "#print axioms "$0}' names >> Verify.lean
 lean_check Verify.lean > ax
 cut -d"'" -f2 ax | cmp names -
 if grep -Ev "^'[^']+' (does not depend on any axioms|depends on axioms: \[(Classical.choice|Quot.sound|propext)(, (Classical.choice|Quot.sound|propext))*\])$" ax; then exit 1; fi
 cat ax
 echo "$ns exact name and axiom checks $n"
}
(cd planes/code
 lean_check -o Cert.olean Cert.lean
 echo 'import Cert' > Verify.lean
 check_names Rigid 111 Cert.lean
 cat > Ref.lean <<'LEAN'
import Cert
open Rigid
example : total w18 - total w16 = 380 := by decide +kernel
example : total vis16 + total w8 = 143 := by decide +kernel
example : slots (-1) 3 = 3 := by decide +kernel
example : (dims w16).sum + total w14 = 191 := by decide +kernel
LEAN
 lean_check Ref.lean
 sed -e 's/= 380 /= 381 /' -e 's/= 143 /= 142 /' -e 's/= 3 /= 4 /' -e 's/= 191 /= 192 /' Ref.lean > Bad.lean
 negative Bad.lean 4)
(cd screens/lean
 (cd ..; bash src/lean.sh > formal.log; tail -1 formal.log; for f in lean axioms rejections; do cmp logs/$f.log "$base/screens/logs/$f.log"; done)
 echo 'import Inputs' > Verify.lean
 check_names W16 500 Core16.lean Ledger.lean Matrices.lean Classification.lean Characters.lean Rigidity.lean Geometry.lean Inputs.lean
 echo 'import Inputs
open W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192' > Ref.lean
 awk '/^theorem verify_/ {print "example : valid "$5" "$6" "$7" ("$8" + 0) = true := by decide +kernel"}' Matrices.lean >> Ref.lean
 lean_check Ref.lean
 sed 's/ + 0)/ + 1)/' Ref.lean > Bad.lean
 negative Bad.lean 84)
