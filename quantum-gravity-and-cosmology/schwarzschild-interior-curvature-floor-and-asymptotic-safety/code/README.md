# Sharp four-dimensional Schwarzschild interior curvature floors, effective-field-theory matching ceilings, and asymptotic-safety black-hole entropy roots

Jannik Schilling · 31 December 2026

This deposit includes the article source, the inputs for both smoothed scalar functions, the interval calculations, independent checks and a partial Lean formalization. It can be used offline with the listed software installed. Run commands from the unpacked directory with Python assertions enabled.

## Checking the recorded results

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

The default check uses the Python standard library. It verifies files against the internal manifest, parses the clean and deliberately failing Lean sections separately, checks the numerical build records and processes the exact dyadic endpoints. It tests the input cells by rational arithmetic, the algebraic relations among output intervals, 14 changed table entries, the 12-way intersections and inclusion of the independent decimal points. It compares all eight headline root, mass and charge quantities with independent integer interval certificates.

## Recomputing results

The following options can be used separately on different machines. Each includes the default check. The commands create no network connections. The C++ and Lean builds use temporary directories. The archived tables and logs are read-only inputs.

```sh
python3 -B verify_all.py --python
python3 -B verify_all.py --arb
python3 -B verify_all.py --lean
```

* The first command repeats the symbolic identities, exact lapse calculation, integer interval integrations and decimal point checks. The recorded environment used CPython 3.12.3, SymPy 1.14.0 and mpmath 1.3.0. The comparison with the five text logs is byte-sensitive, including the formatting of symbolic polynomials.
* The second command needs a C++17 compiler, FLINT 3 with Arb, MPFR, GMP and the address and undefined-behavior sanitizer runtimes. The archived builds used Apple Clang 21 with FLINT 3.6.0 on arm64 (A) and GCC 13.3 with FLINT 3.0.1, MPFR 4.2.1 and GMP 6.3.0 on two x86-64 Linux systems (B and C). The driver selects clang++ on Darwin and g++ on Linux. For nonstandard locations configure CPLUS_INCLUDE_PATH and LIBRARY_PATH. Each program runs serially with one FLINT thread, two precisions, two compilation modes and four negative tests per configuration. An optional Linux cgroup v2 check is enabled by CHECK_MEMORY_LIMIT=1. The memory-limited build used a 2,200,000,000-byte scope with swap disabled. For example, on a machine configured for transient scopes use the following command.

```sh
systemd-run --scope -p MemoryMax=2200000000 -p MemorySwapMax=0 env CHECK_MEMORY_LIMIT=1 python3 -B verify_all.py --arb
```

* The third command needs Lean 4.37.1 and already built Mathlib at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Supply the Lean executable through LEAN or PATH. Set LEAN_PATH to absolute compiled library directories for Mathlib and its dependencies. One way to obtain this setting is to run `lake env printenv LEAN_PATH` in the matching, already built Mathlib project. Use absolute paths because compilation occurs in a private working directory. Expected error diagnostics appear only after the clean axiom reports in the mutation checks.
* With all dependencies present, `python3 -B verify_all.py --all` runs all three groups. The reproduction checks individual propositions and numerical programs. The geometric existence, weak regularity and interpretation arguments are given in the article.

## What the tables mean

The two programs must be indexed separately. The verifier uses the source bytes of `src/verify.cpp` in place of its include directive in `src/horizon.cpp` for the second build. The first line of each build record hashes the exact translation unit. Environment codes replace machine names. The remaining records give versions, flags, status, maximum child memory and expected failures. Release and sanitizer results at equal precision on the same system coincide byte for byte. Across different arithmetic installations a fresh result can have different endpoints. The live comparison reports matching environments and tests the fresh intervals against values independently computed inside the common intersections.

Each line of a numerical TSV contains a label, integers l, u, e and a decimal display. The authoritative interval is [l,u] times 2^e. The 24 tables contain 4,296 rows. There are 264 results in the first program and 94 in the second, giving 358 qualified results with 316 distinct bare names. The 42 common strings refer to different chart origins. The first program uses index j for j/256. The second uses it for 18/13 + j/256. Four negative variants per table are recorded by their expected exit code 42 and specific reason.

The sharp constant is 96 divided by the square of the terminal U. The first program uses logarithmic radius and real Taylor tubes. The independent computation in `src/enclose.py` uses areal radius, integer bounds and a complex-disk truncation estimate. The separate `src/lapse.py` proves a peak below 232 by Bernstein bounds on a two-function example. The exact one-function coefficient assumes a locally absolutely continuous first derivative off the center and matching of both value and slope.

## Scalar shooting data

All numerical inputs are in `data/`. Each row of `centers.json` contains six exact decimal strings in the order h(0), h(a), t(a), t(0), pole coordinate, slope there, with a = 18/13, h = pi^2 times the scalar function and t its derivative. Rows are S1 then S2. The last two coordinates are retained for identification. The original 512-bit result in `shooting.txt` lists S2 first. Its scalar-denominator tests concern the flow and are distinct from the Einstein trace test. The decimal origin cells, chart centers and radii used by the ball programs are in `charts.json`. The inclusion check links those fields to the constants in the compiled sources.

The existence and analytic matching of the germs within the supplied shooting boxes are premises. No earlier shooting project, its code or file paths are needed to reproduce the conditional result. The programs do not infer equality of germs from overlapping numerical ranges. They use the displayed four-dimensional smoothed equation, select the negative sheet at the second center, and count the Einstein trace zeros only up to 18/13 + 250/256. The independent proof in `src/roots.py` uses an absolutely summable power series norm. The decimal checks in `src/independent.py` have no role in proving a sign. The Lorentzian Weyl coefficient remains free.

## Rebuilding the article and checking printed numbers

Run the following with a new output directory. The supplied article contains the same sources and vector figures as the submission archive.

```sh
cp -R article build
cd build
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdftotext -raw manuscript.pdf numeric.txt
cd ..
python3 -B textcheck.py build/numeric.txt build
```

The reference build used pdfTeX 1.40.24 (TeX Live 2022), REVTeX 4.2, Palatino and Pazo fonts, microtype, geometry, AMS packages, mathtools, bm, booktabs, graphicx, xcolor and hyperref. The three vector PDF files can also be regenerated individually with pdfLaTeX and TikZ from the TeX files in `figures/`. The coordinates for the curves in the first and third figures are fixed plotting samples. They carry no interval decisions.

The printed-number check uses Poppler 26.12.0 in raw order. It compares the ordered digits with the source, accounting for page and equation numbering, citations, superscript placement, the bibliography and floating tables and diagrams. It treats printed decimal results separately, checking signs, exponents, rounding or directed prefixes against enclosures. Structural integers, figure ticks and literature locators are source comparisons. This verifies transcription and selected derived inequalities. It cannot certify the physics of an input assumption. Other TeX or extraction versions can change pagination, text order or byte identity.

## Reading the evidence

* `certificates/lean.log` records 33 clean declarations and the 33 deliberate changes. The standard dependencies are propext, Classical.choice and Quot.sound.
* `certificates/roots.log` reports the two independent root widths through endpoints and the six segment covers. `certificates/enclose.log` gives the independent sharp coefficient bracket.
* `certificates/independent.log` supplies all 358 decimal checks. `certificates/pins.log`, `certificates/algebra.log` and `certificates/lapse.log` give input inclusion, 37 algebra identities and the four Bernstein lists.
* `certificates/publication.txt` records the typesetting and text checks. The internal SHA256SUMS lists all other deposited files besides itself.
