#!/bin/bash
set -eu
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
: "${LEAN_PATH:?Supply the Mathlib and dependency search path for Lean 4.37.1}"
i=0
while IFS= read -r expr; do
 i=$((i+1))
 sed "$expr" RN.lean >"Bad$i.lean"
 ! cmp -s RN.lean "Bad$i.lean" || exit 1
 if lean "Bad$i.lean" >"failure$i" 2>&1; then echo "SURVIVED $expr";exit 1;fi
 grep -q 'error' "failure$i"
 echo "rejected $i $expr"
 grep -m1 'error' "failure$i"
done <<'END'
s/=1-d\^2 :=/=1+d^2 :=/
s@/d = 4 :=@/d = 5 :=@
s/(k+1)\*(k-4)/(k+1)*(k-3)/
s/(l+1\/2)\^2-1\/4/(l+1\/2)^2+1\/4/
s/u-v-2\*a\*v/u-v-3*a*v/
s/1+f\^2-tr/1+f^2+tr/
s/+2\*x\*c$/-2*x*c/
s/(r-1)\^2\*(r+2)=r\^3-3\*r+2/(r-1)^2*(r+2)=r^3-2*r+2/
s/+20\*s\^7+8\*s\^9/+20*s^7+9*s^9/
s@=1/504 :=@=1/505 :=@
s@=31/9504 :=@=31/9503 :=@
s@=59/5544 :=@=60/5544 :=@
END
test "$i" = 12
