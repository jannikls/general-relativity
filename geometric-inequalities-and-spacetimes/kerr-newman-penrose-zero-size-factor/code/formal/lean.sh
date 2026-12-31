#!/bin/bash
set -euo pipefail
name=${1:-Certificate}
case "$name" in Certificate|Mutants) ;; *) exit 2;; esac
{
 cat "formal/$name.lean"
 if [ "$name" = Certificate ]; then
  awk '/^theorem / { print "#print axioms KN."$2 }' formal/Certificate.lean
 fi
} | { echo "Lean with Mathlib"; lean --version; lean -j3 --stdin; } > "logs/$name.log" 2>&1
