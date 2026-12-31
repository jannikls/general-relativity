# Build environment

The source archive has one main file and a precomputed bibliography. The vector figures are included as PDFs. A standard full TeX Live installation provides the required fonts. The release used TeX Live 2022 and Poppler with the versions and archive digests recorded in [rebuilds.json](rebuilds.json). The hash of the source archive refers to the seven submitted files with their archive metadata.

For a minimal installation lacking the Palatino metrics or Pazo math fonts, the release used the TeX Live [palatino](https://mirrors.ctan.org/systems/texlive/tlnet/archive/palatino.tar.xz) and [mathpazo](https://mirrors.ctan.org/systems/texlive/tlnet/archive/mathpazo.tar.xz) collections in a temporary private TEXMFHOME. Check the package hashes before use. Current mirrors may change. The distribution already supplied the Pazo map entries. The private pdftex.map consisted of the existing distribution map followed by the contents of fonts/map/dvips/palatino/upl.map from the Palatino collection. No system files need changing. The fully configured environment uses the same TeX search path for both isolated builds.

After extracting into an empty working directory, use the commands below.

~~~sh
export SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1 TZ=UTC
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode manuscript.tex
bibtex manuscript
for pass in 1 2 3
do
  pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode manuscript.tex
done
shasum -a 256 manuscript.pdf manuscript.bbl
~~~

Compare the final logs and hashes. The first pass collects references, so only the converged output represents the release. The source suppresses PDF creation timestamps, file path metadata and trailer identifiers. Font and engine changes can affect binary reproducibility across installations.
