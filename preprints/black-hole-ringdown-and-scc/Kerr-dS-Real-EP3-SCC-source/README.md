# Real-parameter cubic exceptional points and an all-spin spectral bound for massive scalar fields on Kerr–de Sitter black holes

Jannik Schilling · 28 December 2026

## Build the paper

The publication file is `Kerr-dS-Real-EP3-SCC.pdf`. Extract `Kerr-dS-Real-EP3-SCC-source.zip` into an empty directory and run the following commands there.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B build.py
```

The build uses Python 3.12 and pdfLaTeX. It checks the bundled TeX Live font archives, unpacks them into a temporary local tree, sets a fixed date and runs three passes with shell escape disabled. It checks the final log for errors, warnings, missing characters, unresolved references and overfull or underfull boxes. The two vector figures and inline bibliography are included. Building the paper requires neither the code ZIP nor a network connection.

The tested engine is pdfTeX 1.40.24 in TeX Live 2022 with REVTeX 4.2e. Required packages include PSNFSS, mathpazo, microtype, geometry, AMS math and fonts, mathtools, bm, booktabs, graphicx, xcolor, hyperref and Latin Modern for monospaced text. See [the font package notes](tools/texlive/README.md) for the cached Palatino and Pazo Math releases. Other TeX releases can change PDF bytes or line breaks. With all fonts installed, the minimal TeX inputs are `manuscript.tex`, `figures/cusp.pdf` and `figures/ratios.pdf`.

## Verify the numerical work

Extract `Kerr-dS-Real-EP3-SCC-code.zip` alongside the source files. It supplies `code/` with its own checksums. Read [the replay instructions](code/README.md) for the environment and stages. Use the versions in `code/requirements.txt`. A replay rewrites the logs, tables and diagnostic figures, so run it in a fresh extraction. The proof checks rely on assertions.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
(cd code && shasum -a 256 -c SHA256SUMS && python3 -B verify_all.py)
(cd code && python3 -O -B verify_all.py)
```

The last command is a negative control. It must exit nonzero with `RuntimeError: no optimization`. The analytic high-frequency proof is in Section III and in `code/HIGH_M.md`.

## Check the transcription and figures

Run the following checks after building the PDF. They also work with the distributed code logs. The PDF audit uses TikZ and Poppler's `pdfinfo`, `pdffonts`, `pdfimages`, `pdftotext` and `pdftoppm` on PATH.

```sh
python3 -B audit_manuscript.py
python3 -B check_pdf.py
```

* The source audit reconstructs all 128 reported values from the logged enclosures, settings, counts, bounds and independent diagnostics. The two endpoints of each reported enclosure must round to the same value. Checks cover both cubic cases, all double-root offsets and signs, every simple-mode ratio, real crossings and all 14 arXiv identifiers.
* A digest compares the theorem and math definitions and the full scientific text with the preprint before the typography change. The ordered inventory separately checks literals, signs, comparison operators, exponents, datum positions and figure scales. The audit checks authorship, disclosure wording and paper terminology.
* The PDF audit checks signed decimals, integer settings and strict bounds in their rendered contexts. It rebuilds both TikZ figures from the computational outputs and compares the figure PDFs byte for byte. It rebuilds the paper with regenerated literals, then compares the full numerical sequence, extracted page text and every rendered page. It also checks the author and disclosure, embedded Type 1 fonts and absence of raster images.
* To regenerate the publication figures in place in a working copy, run `python3 -B make_figures.py` and then rebuild the paper. The SVGs in the code ZIP are separate diagnostic plots.

The replay checks the symbolic computations and numerical certificates. Functional analysis and the physical interpretation of the results require mathematical review. The exterior bound alone does not establish nonlinear strong cosmic censorship.

Each ZIP carries its own manifest. The top-level `SHA256SUMS` covers the project as delivered. Check that manifest before rebuilding in place because build logs contain local paths.
