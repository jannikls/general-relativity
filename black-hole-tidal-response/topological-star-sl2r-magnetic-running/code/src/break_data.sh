#!/bin/bash
# Run only beside a successful Arb build in the remote scratch directory.
set -euo pipefail
ulimit -c 0
./balls >/dev/null
echo 'unchanged Arb data accepted'
job=$(mktemp -d "$PWD/break.XXXXXXXX")
trap 'rm -rf -- "$job"' EXIT
cp ./*.dat "$job/"
mutate(){
    local file="$1" col="$2" pattern="$3" message="$4" status=0
    awk -v col="$col" -v pattern="$pattern" '
        !seen && $0 ~ pattern {$col=$col+1; seen=1}
        {print}
        END{if(!seen)exit 1}
    ' "$file" > "$job/$file"
    (cd "$job" && "$OLDPWD/balls") >"$job/out" 2>&1 || status=$?
    [[ "$status" -eq 1 ]]
    grep -Fx "FAIL $message" "$job/out" > /dev/null
    echo "REJECT $file $pattern column=$col by $message"
    cp "$file" "$job/"
}
for ell in 1 2 3 4 5; do mutate coefficients.dat 7 "^$ell " 'magnetic resonance'; done
mutate density.dat 4 '^8 ' 'cap expression'
mutate horizon.dat 3 '^4 ' 'hole expression'
