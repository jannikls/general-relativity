#!/bin/bash
set -eu
cd "$(dirname "$0")"
for f in roots rays kundt; do
  pdflatex -halt-on-error -interaction=nonstopmode -jobname="$f" layout.tex > "$f.txt"
  if grep -Ei 'warning|overfull|underfull|^!' "$f.log"; then exit 1; fi
done
