# Printed numerical record

The reference is the 29-page manuscript with SHA-256 a929b4c132d25e2db0a797407cb477a1956eacd7a5d1d8ac812f7432d506269b. The reference extraction uses Poppler 26.12.0. Run the following in the extracted code directory, adjusting the PDF argument to its actual location.

```sh
python3 validation/benchmarks.py manuscript.pdf
```

The register includes every digit-bearing token from the layout extraction, including repeated numbers, figure labels, page numbers, subscripts, powers, section references, bibliographic identifiers and years. Each token is one or more digits followed optionally by a decimal point and one or more digits. Signs and units belong to the surrounding mathematical expression. Ordinals in Roman numerals contain no decimal digits. Line and column refer to the layout output after splitting at page breaks, with numbering starting at one. File references identify the relevant material for that page or expression.

All 1,864 tokens are compared in order, and all 5,045 digits agree in per-page inventories across layout, standard and raw text extraction. Different Poppler releases can differ in whitespace and in separation of adjacent mathematical indices. For example, on page 26 the typeset power of 2.00001 with exponent 41 appears as 2.0000141 in the layout extraction. The equation and its evaluated bound are given in PROOF.md and logs/noise.txt. Treat the typeset expression as authoritative for such joins.

The code makes 271 additional numerical display checks with the extracted data, fit and simulation records, interval enclosures and external budget calculations. These include the separate Newtonian fits, all crossing columns, the two frequency prescriptions, adverse simulation counts, direct short-gap torques and the release and prior substitutions. It verifies the displayed precision of magnitudes at their expected pages. Signs, definitions, mathematical factors, citation metadata, figure ticks and structural numbering were also reviewed against the source, figure files and numerical record. A textual match alone is not an independent test of model validity.
