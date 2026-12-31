# Checking the published figures and numbers

Use a fresh extraction of the source archive, with the supplied manuscript PDF beside it. In this example the source folder is named paper and the code archive has been extracted to a sibling folder. Run from the code archive root. The full comparison used Python 3.12, Poppler pdftotext 26.12.0 and PyMuPDF 1.25.5.

```sh
python3 -B publication/verify_text.py ../manuscript.pdf ../paper
```

The check compares the generated occurrence list with [tokens.tsv](tokens.tsv). To write a new list instead, supply a third argument naming an output file. [Results](results.txt) include the PDF digest and per-page counts. Page and line numbers and columns are one-based, with lines and columns measured in the layout extraction. Different Poppler releases can move whitespace or separate superscripts differently.

A numeric token is a maximal run of digits, including any dot between digit groups, as returned by `pdftotext -layout`. All 2,491 tokens are retained, including folios, references, displayed equation numbers, indices and figure scales. Each page is compared with the bounding-box extraction and a second PDF reader. Every digit of each bounding-box word is matched to a distinct glyph of the same value inside that rectangle, with 0.35 point tolerance. All 4,562 digit glyphs must be used. The program resolves joined exponents, subscript and superscript pairs, and compares embedded figure numerals with the three individual vector PDFs. It also checks the text against the TeX and bibliography numerals and accounts for generated labels.

This is a text and transcription check. It cannot certify mathematical deductions from a matching numeral. A second layer in [values.py](values.py) checks published enclosures, rounding, orbital ceilings and quantitative comparisons against the supplied ball records with rational arithmetic. The exploratory survey and the earlier discrepant result are tracked separately. Recompute the underlying analytic and numerical checks as described in the main README.

## PDF reproduction

The release builds used pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022 with REVTeX 4.2, Palatino and Pazo fonts, microtype and the packages listed in the preamble. The three plots are already in the source archive. In each fresh extraction run

```sh
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
shasum -a 256 manuscript.pdf
```

The bibliography style preserves the supplied literal author strings and linked titles. The supplied BBL also permits compilation without BibTeX. Two isolated full builds produced the same bytes as the release, one starting with the BBL and one regenerating it from the bibliography. The second build used a different time zone. The comparison is for the stated toolchain, with no expectation of byte identity across different releases of the typesetting system.
