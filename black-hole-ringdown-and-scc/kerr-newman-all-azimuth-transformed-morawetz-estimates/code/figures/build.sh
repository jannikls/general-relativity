set -eu
for f in regimes trial coverage; do
 pdflatex -interaction=nonstopmode -halt-on-error -jobname="$f" "\def\artname{$f}\input{common.tex}" > "$f.build" || { tail -20 "$f.build";exit 1; }
 pdfinfo "$f.pdf" | grep 'size:'
 pdfimages -list "$f.pdf"
done
