# Manuscript and number checks

The linked edition has 30 pages, three embedded vector figures and 44 bibliography entries.

| File | SHA-256 |
|---|---|
| manuscript.pdf | `2b1a393c8d838af75e5423911ff15a7f80cdd663f645e3ce1cd294e6820c3e31` |
| arxiv-submission.tar.gz | `ebb6a21069e6e4b0a5118de684edd467ca2ac4ce857f360e07f818231ba8f204` |

## Rebuild

Extract the seven arXiv members into an empty directory. Use pdfLaTeX with REVTeX 4.2, Palatino, MathPazo, Latin Modern and microtype. Both isolated rebuilds on TeX Live 2022 (pdfTeX 1.40.24 and BibTeX 0.99d) returned the PDF digest above. The TeX Live runtime archives for palatino and mathpazo used for the font files had SHA-256 digests `a5950b7ce364231aace8830cdedbe6ab511bfe663a2f1ba0bd270e618463b6f1` and `b42822082e609bc2c707bb2657ff5bf6f491718ab391d2c884f7dfed0d51ec15` respectively. Font and package revisions can change the bytes.

```sh
set -eu
export SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1 TZ=UTC
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
bibtex manuscript
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
done
shasum -a 256 manuscript.pdf
pdfimages -list manuscript.pdf
```

The final typesetting and bibliography passes have no errors, warnings or bad boxes. The image listing contains no image rows. The three vector PDFs are supplied directly in the arXiv files. Their editable TikZ sources are in the figures directory of the research archive. Compile each with pdfLaTeX to remake the drawings. The radial drawing uses the interval contributions printed by the profile evaluator in [run A](../logs/arb_A.txt).

## Extracted numbers

After rebuilding, set `PAPER` to the path of that directory, including the generated auxiliary files, then run from the root of the research archive

```sh
python3 -B verification/verify_numbers.py "$PAPER"
```

The [verifier](verify_numbers.py) counts integer and decimal strings, including leading-dot decimals and zeros. Operators and signs are separate mathematical glyphs. It derives the expected multiset from the typesetting source, rendered bibliography, auxiliary label and citation map, section equation counts, page and theorem counters and the labels in the three vector files. It accounts for compressed citation ranges and contiguous digit strings in powers such as ten raised to fifteen. No scientific value is inferred by treating a superscript as another digit of its base.

All 2,097 raw-text tokens are accounted for. The [ledger](numbers.tsv) records their order within each page and is compared independently of the multiset. The default and layout readings each have 2,089 tokens. Poppler 26.12.0 sometimes joins a stacked fraction or index pair and once separates a power in the earlier-comparison table. The verifier records the reading-order changes explicitly by page. All three modes agree on the 3,852 digits. Other Poppler releases can differ in spacing and reading order.

This is a completeness and transcription test. Scientific support comes from the proofs and enclosure records. The following crosswalk gives the relevant evidence.

| Numbers in the paper | Basis |
|---|---|
| Classical sign and frame coefficients, finite cold parameters | Plane proof, quaternion inequality and [separate enumeration and moment estimates](../logs/bounds.txt) |
| Periodic sampled actions | [Complex matrix output](../logs/toron_A.txt), [alternate half-angle evaluation](../logs/bounds.txt) |
| Four model and corrected actions, residuals, slack, benchmark percentages, angular and torus caps | [Profile balls](../logs/arb_A.txt), [matrix balls](../logs/matrix.txt), and the analytic repair in the paper |
| Gauge, insertion, packing and pressure coefficients | [Two-precision envelopes](../logs/floor_A.txt) and [independent constants](../logs/bounds.txt) |
| Earlier conditional thresholds and one-link discrepancies | [One-link check](../logs/entropy_A.txt), [scalar comparison](../logs/floor_A.txt) and [second Bessel expression](../logs/bounds.txt) |
| Standard errors, replica extrema and geometric means | [Stored summaries](../logs/summary.txt) and [estimator definitions](../MEASUREMENTS.md) |
| Theorem reports, negative tests and selected replay counts | [Lean](../logs/lean.txt), [numerical controls](../logs/numerical-mutations.txt) and [row hashes](../logs/sample.txt) |
| Earlier finite-width trials and literature identifiers | Citations in Section I and [priority notes](../PRIORITY.md) |
