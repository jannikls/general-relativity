#!/bin/bash
set -eu
cd "$(dirname "$0")"
: "${LEAN_PATH:?use lake env or supply the Mathlib search path}"
export LEAN_PATH="$PWD:$LEAN_PATH"
export L=lean
"$L" --version
mkdir -p mut
one_mutation () {
    set -eu
    n="$1"
    IFS='|' read -r f target before after <<< "$(sed -n "${n}p" cases.txt)"
    dest="mut/Case$n"
    # Compile a self-contained copy of the original statement and proof, in a fresh namespace.
    awk -v f="$f" -v t="$target" -v b="$before" -v a="$after" '
    BEGIN {print "import " f; print "open Cls " f; print "namespace Mutation"}
    /^theorem / || /^end/ {if (on) exit; on=($2==t)}
    on {i=index($0,b); if(i && !done) {$0=substr($0,1,i-1) a substr($0,i+length(b)); done=1}; print}
    END {if(!done) exit 3; print "end Mutation"}' "$f.lean" > "$dest.lean"
    if timeout 90 "$L" -j2 "$dest.lean" > "$dest.log" 2>&1; then echo "$n ACCEPTED $target"; exit 1; else rc=$?; fi
    if [ "$rc" != 1 ] || ! grep -Eq 'Case[0-9]+.lean:[4-9][0-9]*:.*error|Case[0-9]+.lean:1[0-9]:.*error' "$dest.log" || grep -Eiq 'unexpected token|unknown identifier|unknown module|invalid import|timeout|maximum heartbeats|failed to synthesize' "$dest.log"; then
        echo "$n INVALID $target $rc"
        exit 1
    fi
    echo "$n REJECTED $f.$target $before -> $after"
}
export -f one_mutation
seq 1 "$(wc -l < cases.txt)" | xargs -P 5 -n1 bash -c 'one_mutation "$1"' mut
