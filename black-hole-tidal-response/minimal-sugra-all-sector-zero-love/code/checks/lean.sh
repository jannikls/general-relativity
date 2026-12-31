set -eu
cd lean
for t in ../logs/rejected/*.txt; do n=$(basename "$t" .txt); cp "$t" "$n"; done
bash ../src/check.sh Cap Sources Minors Radial1 Radial2 Radial3 Radial4 Physics Full Breaker
bash ../src/check.sh BadRadial1 BadRadial2 BadRadial3 BadRadial4 BadSources
python3 ../checks/lean.py make
status=0
bash ../src/check.sh AttackCap AttackSources AttackBreaker AttackRadial1 AttackRadial2 AttackRadial3 AttackRadial4 || status=$?
echo "unmarked negative group wrapper exit $status"
if grep -q failed= ../src/check.sh; then test "$status" -eq 1; fi
python3 ../checks/lean.py verify
