# Two-mode rigidity of four-dimensional metric gravity

Jannik Schilling · 31 December 2026

This archive accompanies the 34-page manuscript on vacuum rigidity through eight derivatives, the restricted ten-derivative test, pp-wave visibility and polynomial contact growth. All paths below start at the archive root.

## Scientific scope

The cubic result assumes the full flat spectrum, actual regular weak symmetric branches with convergence of the required metric jets, and the Einstein bound on physical analytic data in the isolated extremal-spin sector. The quartic result uses the flat spectrum and the local spacelike data bound on homogeneous waves. The exact localized growth law applies to the Einstein plus quartic representative. The leading ten-derivative test allows seven vacuum columns, four specified single-Ricci columns and a free quadratic Ricci multiplier and derivative per point. Lower changes must not induce other untested terms in this operator. The two completed frequency survivors are given in the paper and reconstructed by independent/sensitivity.py.

Existence of the corrected Taub branches, the classification of arbitrary Ricci completions at ten derivatives, and a general inference from frozen coefficients remain open. The all-orders theorem concerns balanced complex on-shell polynomial contacts with at least four legs. RESTRICTION.md proves coverage of the pp and plane charts, including the distinction between noncancelling proportional hard null momenta and cancellation.

## Read and validate

Use Python 3.12 with assertions enabled and a trusted copy of SHA256SUMS. File hashes provide integrity relative to that manifest. They do not authenticate a publisher. On a compute machine, in a clean extraction, use

```sh
sha256sum -c SHA256SUMS
python3 -B code/verify.py
python3 -B code/reader_tests.py
```

The standard-library verifier checks the complete manifest, momentum equations, little-group degrees, unsimplified orbit sums, ranks, named minors, selected matrix, proof declarations, axiom lists and numerical receipts. The reader tests use temporary copies. They check a missing manifest, a duplicate label with updated hashes, a trailing token and an altered decimal. Keep new output outside the extracted tree. The verifier rejects extra files.

## Recompute

Use a fresh disposable extraction on a compute machine for each group of commands below. The proof and interval drivers create temporary products in the working directory. Do not mix them with a pristine extraction for integrity checking. Delete the disposable copies when finished.

### Symbolic reconstruction

The tested environment is Python 3.12.3 with SymPy 1.14.0 and python-flint 0.9.0. Use the same versions for byte comparisons. The first command builds the eleven exact outputs and two generated Lean files in a temporary directory, compares their bytes and removes that directory. The other four commands run separate implementations against the stored witnesses.

```sh
python3 -B code/replay.py
python3 -B independent/frame.py
python3 -B independent/contacts.py
python3 -B independent/plane.py
python3 -B independent/sensitivity.py
```

The primary data are in logs/taub.txt, logs/plane.txt, logs/chiral.txt, logs/count.txt, logs/visibility.txt, logs/matrices.json and logs/contact.json. The latter uses keys (weight, chiral count, antichiral count, extra derivatives). Each rank array gives dimension, pp rank, plane rank and unrestricted hard rank in order. The generic and restricted witnesses are separate. Logs of the reconstruction and four independent calculations are collected in logs/rebuild.txt.

The exact projected matrix is in logs/selected.json. The first line of logs/minor.txt gives the determinant followed by the eleven rows. Its columns are the seven vacuum entries and the four mixed entries in manuscript order. The tenth-derivative projection has rank ten before the rotating row and eleven afterward. The raw complex rows are under quotient in logs/matrices.json. The separate tilt array records exploratory slopes. The projected minor uses only spacelike cuts. The contact determinant stream logs/contact-minors.txt begins with the number of named records. Each record gives the name, size, determinant and square matrix.

### Lean

Use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) with a compatible Mathlib environment and its dependencies on LEAN_PATH. Set LEAN to the compiler executable if needed. The driver uses GNU sha256sum and sed on Linux.

```sh
bash code/proofs.sh
```

The accepted five files contain 83 theorems with zero admissions. Five report no axioms and 78 use only propext, Classical.choice and Quot.sound. In logs/lean.txt the expected negative diagnostics concern ten edits in Bad.lean and one each in Order.lean, Difference.lean and Minor.lean. These generated negative files are separate from accepted proofs. The algebraic checks start after formation of the coefficient equations. Geometry, localization, Cauchy data, character theory, chart coverage and the general spinor proof remain written arguments.

### Interval arithmetic

The tested machines A, B and C used FLINT 3.6.0 on Darwin arm64 and FLINT 3.0.1 on two Linux x86-64 systems. The C++17 program uses two standard worker threads. For Linux install FLINT and GMP development headers and GNU time. The Darwin branch assumes the standard Homebrew include and library locations. Run the fault driver on Linux in a fresh copy.

```sh
bash code/balls.sh
python3 -B code/faults.py
```

The records are logs/arb-A.txt, logs/arb-B.txt, logs/arb-C.txt and logs/faults.txt. At 256 and 512 bits all 300 contact enclosures and six joint enclosures include the stated integers and exclude zero. The fault driver isolates the unchanged worker at each precision behind an exception-catching entry point. Sixty numerical and structural corruptions per precision account for 120 rejections. Three further malformed input tests per precision cover duplicate labels and trailing data in each stream. The C++ reader checks uniqueness, membership, size and exhaustion. The Python verifier also binds each label to independently selected pivots.

## Publication checks

The reference PDF has SHA-256 `0f0de5daaaa3c61f2166851b95eac0f4b1b1df231e13ea99b837425252b9b3a3`. Rebuild the separate source archive with pdfLaTeX, BibTeX and two further pdfLaTeX passes on manuscript.tex. The two isolated builds used TeX Live 2022 and standard Palatino and Pazo fonts. The vector figures are included in that archive. Their standalone TikZ sources are supplied here under figures and each compiles with pdfLaTeX. Use a disposable directory for compilation.

To reproduce the numeric comparison, point SRC to the unpacked source archive with the compiled PDF and supplied bibliography. Use Poppler pdftotext in raw order. Extraction conventions may vary between versions.

```sh
set -eu
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
cp "$SRC/manuscript.tex" "$SRC/manuscript.bbl" "$out/"
pdftotext -raw "$SRC/manuscript.pdf" "$out/raw.txt"
for f in taub dispersion ranks
do
  pdftotext -raw "$SRC/figures/$f.pdf" "$out/$f.txt"
done
python3 -B code/pdf_tokens.py "$out"
```

A token is a maximal run of decimal digits with optional dot-separated parts. Counts include indices, powers, page and equation numbers, citations, dates and bibliography. The checker reconciles literal multiplicities by section, checks structural numbers separately and compares signed result tables, exact fractions, vectors, the determinant and computational counts against certificates. A printed base ten followed by an adjacent superscript is normalized in the source comparison. This check is for transcription and coverage. It cannot certify the mathematical interpretation of a formula. The record in logs/publication.txt reports 1717 of 1717 tokens.

The original 57-file input manifest has SHA-256 `fa8497cb0a2174789ba43eddc81ae44b932814e24135e45121652a03c0c62fd3`. Its ordered content digests appear without private file names in logs/input-record.txt. The corrected intermediate manifest has SHA-256 `4dbbb1e37330aef023e8eb1132b39d45dc61caaf85811a4ddd9746070130a128`. This public edition has its own manifest. It includes a hardened standalone interval reader, portable drivers, independent calculations and fresh execution records in place of machine-specific launchers and historical search metadata.
