#!/bin/sh
set -eu
export SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 TZ=UTC LC_ALL=C
unset TEXINPUTS TEXMFOUTPUT BIBINPUTS TEXMFDBS TEXMFCNF TEXMFCONFIG TEXMFVAR
name=Vacuum-AdS4-Standing-Geon-Splitting

# Use the same font files even on a minimal TeX Live installation.
TEXMFHOME=$(mktemp -d "$PWD/.fonts.XXXXXXXX")
export TEXMFHOME
trap 'rm -rf "$TEXMFHOME"' EXIT
(
  cd tools/texlive
  shasum -a 256 -c <<'HASHES'
a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1  palatino.tar.xz
b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15  mathpazo.tar.xz
HASHES
  for package in palatino mathpazo; do
    tar -xJf "$package.tar.xz" -C "$TEXMFHOME"
  done
)

typeset() {
  pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode "$1.tex" >"$1.stdout" || {
    tail -45 "$1.stdout"
    exit 1
  }
}
check_log() {
  if grep -Ei 'warning[: (]|overfull|underfull|^!|error:|LaTeX Error|Package .* Error|Missing character|undefined references|multiply defined' "$1.log"; then
    exit 1
  fi
  echo "PASS $1 converged errors=0 warnings=0 overfull=0 underfull=0"
}
(
  cd figures
  for figure in resonant_cascade elliptic_splitting; do
    typeset "$figure"
    typeset "$figure"
    check_log "$figure"
  done
)
for pass in 1 2 3; do typeset manuscript; done
check_log manuscript
cp manuscript.pdf "$name.pdf"
