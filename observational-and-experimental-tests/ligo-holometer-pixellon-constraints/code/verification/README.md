# Manuscript verification

The checked manuscript is the 30-page PDF with SHA-256 e8fa371fed655bd35be6031abd521af3cf4dfd6aed0edee55f5379a246333ba7. The source tarball SHA-256 is 93b51559de9c106f0a84a7b17a5f972a83f66c41b065407231694d4d912f05ce.

Two separate unpackings yielded the same PDF bytes after one pdfLaTeX pass, one BibTeX pass and three further pdfLaTeX passes. Both regenerated bibliographies matched the distributed BBL. Final logs had no errors, warnings, overfull or underfull boxes. The builds used pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022 with the Palatino and Pazo fonts. Cross-version byte identity is not assumed. The three figures and the manuscript contain zero raster images.

## Numeric ledger

Run from the root of the data package with the companion PDF and unpacked manuscript sources. The PDF text comparison uses Poppler pdftotext 26.12.0. Other versions may change positioning and whitespace.

    python3 -B verification/tokens.py manuscript.pdf typesetting
    python3 -B verification/values.py > regenerated.tsv
    cmp regenerated.tsv verification/values.tsv

The first command requires the actual PDF and the directory containing manuscript.tex and manuscript.bbl as arguments. The second runs the numeric display checks on the saved results. Run the latter on a numerical compute host.

* tokens.tsv lists all 1,850 layout occurrences, with page, line, column, neighboring text and check. A token is a maximal run of digits optionally followed by a decimal point and a run of digits. In particular S5, references and page numbers are counted. The layout and bounding-box extractions reconcile page by page with all 1,864 bounding-box tokens. Fourteen merged tokens are annotated, including stacked fractions, the squared Hubble parameter and powers of ten.
* Decimal multiplicities agree exactly with the visible TeX, bibliography and plot labels. All 370 decimal occurrences, 306 distinct magnitudes, are covered. The separate values.tsv maps the magnitudes to numerical comparisons, inputs, conventions and citations. It also checks the continuous-band crossing rounded to whole hertz. The signed calculated entries are tested against the sign in the PDF. Bracketing values, safe outward limits and nearest-value displays use different checks. Larger printed precision does not establish additional experimental accuracy.
* The remaining integer occurrences are reconciled with source numerals, formula indices, plot labels, page and citation sequences, and the reviewed contextual ledger. This is a typesetting and traceability check. A bibliography identifier, a chosen cutoff and an equation label are not independent physical measurements.

The numerical results start at the stored decimal inputs. Inspect logs/balls.log, logs/power.log, logs/sky.log and logs/theory.log alongside the manuscript for independent checks of the data reduction and derivations.
