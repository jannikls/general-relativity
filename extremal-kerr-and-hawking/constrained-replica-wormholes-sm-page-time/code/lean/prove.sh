set -eu
lean --version | grep 'version 4.37.1,'
lean -j2 -DwarningAsError=true -o Replica.olean Replica.lean
echo PROVED
lean -j2 -DwarningAsError=true Report.lean
echo TESTS
rc=0
lean -j2 Attack.lean || rc=$?
test "$rc" = 1
echo REJECTED
