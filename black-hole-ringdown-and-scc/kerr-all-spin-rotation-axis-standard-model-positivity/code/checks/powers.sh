set -eu
cd formal/lean
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$PWD"
for dir in "${MATH_ROOT:?Set MATH_ROOT to a built mathlib project}"/.lake/packages/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$dir";done
lean --version | grep 'version 4.37.1,'
cp ../../checks/{Covariance,FromPowers}.lean .
sha256sum Covariance.lean FromPowers.lean
lean -j2 -o Covariance.olean Covariance.lean
lean -j2 FromPowers.lean >from.log 2>&1 || { cat from.log;exit 1; }
cat from.log
test "$(grep -c "^'Covariance" from.log)" -eq 3
if grep -E 'sorry|warning:|error:' from.log;then exit 2;fi
echo FROM_POWERS_OK
