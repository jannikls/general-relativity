#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./tools/texlive/stage.sh
name=Fourfold-Kerr-Isofrequency
mkdir -p tmp/tex
for pass in 1 2 3; do
    pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode \
        -output-directory=tmp/tex -jobname="$name" manuscript.tex >tmp/tex/console.txt 2>&1 ||
        { tail -45 tmp/tex/console.txt; exit 1; }
done
if grep -Ei 'warning([ :]|$)|error:|Overfull|Underfull|undefined|multiply defined|Missing character|^!' \
    "tmp/tex/$name.log" tmp/tex/console.txt; then exit 1; fi
cp "tmp/tex/$name.pdf" .
tail -4 tmp/tex/console.txt
