# Universal Four-Dimensional Soft-Hair Cube-Root Information Ceiling, Sub-Part-Per-Million Finite Reduction, and Zero-Mode Detector Law

Jannik Schilling  
31 December 2026

This supplement contains source programs, decimal input laws, mathematical notes and verification transcripts. The paper gives the model and the analytic arguments. All entropies use natural logarithms.

## Results and scope

The leading real coherent channel has \(1.53795<r\le C_{1/3}<4.65461\) and \(C_{1/3}<1.00000040\,r\). The sufficient reduction factor is \(1.0000003970190099624\ldots\). Its excess rounds to 0.397019 parts per million. The common finite optimum is unknown. The interval evaluation of the explicit lattice witness is a lower bound for the limiting coefficient. The finite population estimate separately accounts for edges and probability rounding.

For a Schwarzschild soft-only entropy demand of at least \(S\ge10^{26}\) and \(L\le\log(T_{\rm obs}/T_{\rm evap})\), the log-time lower bound is \(0.00991631S^2\). The gain of about 13,317.58 compares exponent coefficients to the analytic uniform band estimate. The bounded news calculation uses a common profile and vacuum fluctuations. The calculation gives the additive cost \(3/2\) for the normalized rectangular pulse. Other shapes require their own profile cost. Free classical sector projections are an additional hypothesis.

## Reproducing the calculations

Use a working copy of the archive and run from its root. Verify the distributed files before creating any new ones. Python assertions must be enabled.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 compare.py
python3 formal_results.py
python3 lean/testCoupled.py
python3 lean/testPoisson.py
python3 verify.py
~~~

The C++ programs require a C++17 compiler and development headers and libraries for FLINT 3 with Arb, MPFR and GMP. The runs used FLINT 3.0.1 and 3.6.0. Set CXX, CPPFLAGS and LDFLAGS for a nonstandard installation. THREADS defaults to 4. The verifier builds temporary copies, runs each program at 256 and 512 bits, and requires specific failures in 13 altered cases. A single suite can be selected with a positional argument, for example `python3 verify.py coupled`. The test scripts for the two Lean modules reconstruct the altered declarations and compare them to the distributed negative inputs.

The independent checks used Python 3.12, python-flint 0.9.0 and SymPy 1.14. Run them with

~~~sh
python3 independent/normalization.py
python3 independent/moments.py
python3 independent/cap.py
python3 independent/upper.py
python3 independent/lower.py
python3 independent/scalars.py
~~~

The 288-bit Hermitian eigenvalue calculation in the lower check may take substantially longer than the scalar calculations. The alternative upper calculation constructs the bins directly from log indices, groups them by active supporting lines and verifies the entire bisection. The cap script uses an independent Bernstein polynomial check and a different admissible selection of Gibbs slopes.

## Reading the files

| Directory | Contents |
| --- | --- |
| cert/baseline | Occupation, harmonic and band normalization. Additional example outputs use stipulated inputs in the source. |
| cert/cap | Positive-cap resolution, comparison lattice, basis energies and polynomial estimates. The cap coefficient is supplementary. |
| cert/poisson | Independent Poisson comparison with square and triangular laws. |
| cert/coupled | Main count correction, bin integration, residual dual, 28-layer law and normalized second mode. |
| independent | Separate symbolic, rational and ball implementations. |
| lean | Positive modules, altered declarations and proof driver. |
| evidence | Verification records, numerical ledger and revision history. |
| figures | Palatino vector plot sources and the optional generator. |

The coupled witness uses `new.txt` with the layer, coset index, symbol count and successive amplitude-weight pairs. The weights are divided by their exact sum. Every disk solve and spectrum used by the witness is regenerated. The optional proposal script takes NumPy and SciPy and uses floating point. Its exploratory objective cannot certify a bound.

The three replica logs are numerical transcripts in the order baseline, cap, Poisson and coupled, each at two precisions. Each log retains the program output and omits machine identifiers, shell timing and scratch locations. The public field names agree with the local rebuild. The comparison program checks exact rational intersections of the printed ball endpoints. The baseline uses different truncation orders at different precision, so its tail terms are compared across replicas at equal precision only. All other fields are checked jointly.

## Formal checks

Use Lean 4.37.1, commit 6be762c4573d467cf3159beda61a8e74cc269a36, and a built mathlib environment at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. With the package root assigned to BUNDLE, run the following command from the mathlib environment.

~~~sh
lake env python3 "$BUNDLE/lean/check.py"
~~~

The driver resolves the import paths and copies only the Lean sources to temporary storage. It compiles the main modules with warnings treated as errors, checks the printed axiom lists against propext, Classical.choice and Quot.sound, and requires a diagnostic in every changed namespace. Main declaration counts are 30 in Coupled, 24 in Poisson and 18 in SoftMemory. The negative files test 30, 17 and 7 changes. Ceiling supplies an additional 30 baseline declarations and 11 changes. A negative file is expected to fail. The numerical hypotheses of a formal implication still require the interval calculations and analytic derivations in the paper.

## Typesetting and numerical ledger

The separate submission archive contains the manuscript, bibliography, bibliography style, generated bibliography and three vector PDFs. In an empty directory unpack it and use pdfLaTeX with REVTeX 4.2, Palatino and Pazo fonts, microtype and the other standard packages listed in the preamble. The verified build used TeX Live 2022 and BibTeX 0.99d.

~~~sh
pdflatex -no-shell-escape -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
~~~

The two clean rebuilds produced the same PDF byte for byte. The plot PDFs are already supplied. To regenerate them compile the three figure sources separately with pdfLaTeX. The optional Python generator also uses NumPy and the independent evidence logs. Its plots illustrate the analytic estimates. Their sampled curves have no role in the interval comparisons.

Run `python3 numerals.py manuscript.pdf` with the actual PDF path to compare Poppler pdftotext output against the ledger. The reference extractor was version 26.12.0 in raw mode. An integer with comma grouping and an optional fractional part counts as one token. The ledger records page, extracted line, index on the line and zero-based digit offset on the page. A glyph check compares every printed digit in sequence with TeX output, including digits from the three figures. Fraction layouts, indices and powers can be flattened in text extraction. The PDF supplies their mathematical layout.

The optional trace check takes a directory containing the traced manuscript and three figure PDFs and their TeX logs. After an ordinary build, use the command below for each job, replacing the job name and input filename for the figures. Use the same input PDFs for the manuscript as in the submission archive.

~~~sh
pdflatex -no-shell-escape -halt-on-error -jobname=manuscript '\tracingoutput=1\showboxbreadth=10000\showboxdepth=10000\input{manuscript.tex}'
python3 numerals.py manuscript.pdf --trace .
~~~

The trace comparison covers every token. A separate set of tests uses interval endpoints, display precision or exact counts for 55 numerical strings. The labels lower and upper denote directed inequalities, prefix checks a truncated decimal and rounded checks nearest display rounding. The distinction matters for formulas, indices, parameters and bibliographic numbers that are simply transcribed.

## Revision and integrity

See [the normalization record](REVISION.md) for the factor of two, mathematical dependencies and interpretation of the checksums. The internal SHA256SUMS covers every distributed file except itself. The article and source archive are separate release files.
