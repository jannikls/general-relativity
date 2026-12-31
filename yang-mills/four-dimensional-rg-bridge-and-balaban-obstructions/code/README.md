# Four-Dimensional Yang-Mills Weak-to-Strong RG Bridge

## All-L≥2 Determinant Doubling, Character Flows, and Balaban Cell Obstructions

Jannik Schilling · 30 December 2026

The paper and typesetting sources are in `paper/`. This deposit concerns finite torus ratios, fixed-depth upper comparators and particular constrained fibers. The continuum Yang–Mills mass gap remains open. See [Scope and interpretation](SCOPE.md) for the distinctions needed to read the certificates.

## Offline verification

Extract to a clean directory. With Python 3.11 or later and Poppler's pdftotext available, run the following from the root. The decimal Laurent recomputation can take several minutes. No network connection or prebuilt proof objects are needed.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The first command verifies all regular members except the manifest itself. On systems with GNU coreutils, `sha256sum -c SHA256SUMS` is equivalent. The second checks the inventory and replay records, recomputes rational and directed-decimal tests, compares independent enclosures, checks the Lean receipts and traces the numerals in the PDF. Run with Python assertions enabled. Use a fresh copy for separate live builds. Generated files would change the inventory.

## Recompute with interval arithmetic

Use a C++20 Clang toolchain with the sanitizer runtimes, FLINT 3 including Arb, MPFR, GMP and GMP C++ development files. The two support headers are included. Set CPPFLAGS and LDFLAGS if headers or libraries are outside the compiler search paths. The checker uses one FLINT thread. OpenMP is unnecessary. The replay uses a private temporary directory and compares complete output bytes.

```sh
export ASAN_OPTIONS=halt_on_error=1:quarantine_size_mb=16
export UBSAN_OPTIONS=halt_on_error=1
python3 -B replay.py
```

On macOS add `:detect_leaks=0` to ASAN_OPTIONS. The optimized and instrumented executables use the same installed dynamic libraries. Sanitizers instrument the compiled checker. The separate independent executable uses signed-overflow traps and a distinct numerical method. The system records in `runs.json` bind the inputs and each output digest. Darwin arm64 used FLINT 3.6.0 and both Linux x86-64 systems used 3.0.1. Each of the three ran ten checks, sequentially on that system, at 256 and 512 bits. Cross-system equality refers to the written enclosures at each precision. These are unsigned reproducibility records.

## Numerical paths

* `reduction/cert/check.cpp` evaluates the paired determinant products, the infinite-grid enclosure, the drift crossing, circle controls, four background tests and the ten-step grid. The four column-pair files contain integer trial velocities. Their lifting order and signs are given in Section XIII. `reduction/cert/recheck.py` uses exact small determinants and independent directed-decimal Laurent convolution.
* `bridge/cert/bridge.cpp` is the translation unit for the longer orbits. It includes the path, cell, folded determinant and sign-transport source fragments. Compile it alone. The integer tests in `bridge/cert/rational.py` enumerate small supports, check cochains, verify the unbounded-label induction and perform a separate rational Hessian test on a less constrained cell.
* `independent/check.cpp` uses FLINT directly. Its sole trial input is a byte copy of `reduction/cert/flux8_4.txt` named `trial.txt` by the launcher. It forms four-dimensional products on all sides 2 through 64, uses a spherical cutoff for the limit, computes Bessel ratios backwards and repeats the flows with different cutoffs. It checks full matrix derivatives and the smaller noncommuting field. `independent/compare.py` compares the two precisions and both principal transcripts.
* [Record formats](RECORDS.md) gives field meanings and error conventions.

## Lean proofs

The supplied source files import Mathlib. Use Lean 4.37.1 and Mathlib commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. From the lean directory, in an environment where that revision and its dependencies are already built and on LEAN_PATH, the commands are

```sh
python3 -B proofs.py
export LEAN_PATH=".:$LEAN_PATH"
python3 -B proofs.py --build
```

The first command checks the two recorded compilations and proof edits offline. The second compiles each original module in the current directory, queries its axiom dependencies and starts a fresh process for each edit. It writes one JSON report per module to standard output. The version and revision in the receipts identify the environment used for this release. For a fresh build check the Mathlib revision in the local checkout independently before setting LEAN_PATH. No library cache is included.

## Paper and vector figures

The source archive has a single main TeX file, its BibTeX database and style, a generated bibliography and three vector PDFs. In a separate extraction use pdfLaTeX, BibTeX and three further pdfLaTeX passes.

```sh
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
```

The builds used TeX Live 2022 with REVTeX 4.2, PSNFSS, Palatino, MathPazo, microtype and the packages listed in the preamble. The PDFs in the figures directory suffice for the paper. To regenerate them with TikZ, run `python3 -B figures/draw.py figures-new` at the deposit root in a disposable copy. The two plots use the independent 512-bit transcript and the cell plot uses the analytic bound. `evidence/rebuilds.json` records two isolated rebuilds from the source archive. Byte equality is asserted for the recorded software environment.

## Digit coverage

`evidence/numerals.tsv` gives the page, token, source and basis. `evidence/numbers.json` gives digit-level source positions and the PDF digest. The scan used pdftotext in bounding-box mode. A token is a digit run with an optional fractional part inside a word. Signs are operators, and digits of exponents are counted. The layout-mode digit multiset is checked separately. Extraction and word grouping can differ among Poppler versions.

For source attribution, four auxiliary typesettings encoded the position of each printable source digit as successive decimal digits of a unique index. Matching the content glyph order across the four variants, with running page numbers removed, recovered the source line and column. The unchanged glyphs were checked as pagination, typeset counters or labels from separate figure PDFs. Digit positions in the original PDF were matched to the bounding boxes with PyMuPDF. The release checker uses the resulting map and requires no auxiliary typesettings. It compares all 2,066 tokens, including 3,355 digits, and checks numerical displays against the records. The ledger establishes transcription and provenance. The proof of a formula still rests on the mathematics.

## Acknowledgments

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
