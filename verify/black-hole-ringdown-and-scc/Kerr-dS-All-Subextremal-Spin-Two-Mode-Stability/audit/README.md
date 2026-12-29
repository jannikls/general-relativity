# Numeric audit

The ledger covers every maximal sequence matching `[0-9]+(?:\.[0-9]+)*` in the PDF text returned by Poppler in content order. Locations are one-based page, line and column positions in `pdftotext -raw`. Poppler can join adjacent indices or split a single expression. Each row retains all numerical source fragments that account for the printed token.

The checker builds an expected digit stream from the TeX in reading order, with bibliographic fields independently enumerated in print order. It reads resolved labels and citation numbers from the auxiliary file of an isolated build, computes the section-local equation and appendix counters and checks them against labels. The floating figures are placed by matching the full unique figure and caption digit sequence to the generated label records and the caption source. Page numbers are accounted for separately. The bar in a mathpazo mapsto arrow is extracted as a 7 on this system and is tagged as a glyph. The reader can reproduce these checks with `tools/numerals.py`.

The test requires exact, ordered digit equality and a bijective assignment to the PDF tokens. An independent layout extraction must give the same digit counts. Coverage is a transcription and provenance test. It does not interpret every numeral as empirical data or establish analytic estimates. The computational checks separately re-expand the integer coefficients, audit the Lean inventory, recompute the interval data and compare the reported quasinormal frequencies. A small computed root discrepancy is a regression test at finite precision.

To regenerate the ledger after compiling the article, run from the article root with Python 3.12, Poppler and the final auxiliary file available.

```sh
python3 -B tools/numerals.py manuscript.aux
```

This compares the result to the shipped ledger. With a different TeX or Poppler version page locations or the extraction of mathematical glyphs may differ.
