# Signed spectral weights above a gap

Jannik Schilling • 31 December 2026

Companion to *Sharp exponential asymptotics for signed Stieltjes ghost-hiding weights in ultraviolet-softened propagators*. The positive band includes zeros. In units of the massless residue the least negative mass for a fully gapped finite signed spectrum and the unit positive band on the ultraviolet ray is asymptotic to \(\exp(\pi c)/(8\pi e c^2)\). The coefficient is about 0.01463745788107979017. The derivation is analytic.

## Reading the results

* [Theorems](DISCOVERY.md), [proof of the sharp constant](EXPONENTIAL_GHOST_THEOREM.md), [measure duality](PROOF.md) and [other powers and conjugate poles](GENERAL_GAMMA_AND_LEE_WICK.md) give supporting calculations. [Physical scope](SCOPE.md), [boundary cases](BREAKER.md) and [related work](LITERATURE.md) explain the assumptions.
* [Lean results](evidence/lean/) include 60 declarations, their axiom dependencies, four empty clean build logs, and diagnostics for 21 separately rejected proof changes. The unconditional bound has exponent log(2)/6 in the unit case. The stronger transfer depends on the rational mesh lemma supplied in the paper. Neither the construction of this mesh nor the coefficient, the upper family, the general type formula or the disk theorem is formalized.
* Three systems returned the same Arb tables at each precision. Each evaluated 15 parameters at each of two precisions, for 90 evaluations. The [independent calculation](evidence/independent.log) uses 100 decimal digits and checks 96 fields at both precisions. It is a point calculation. The Arb balls carry the error estimates. The [mutation results](evidence/numerical-mutations.log) give the expected internal failure in all 18 changed programs and identical output for a control.

## Enclosures
Here C is one, with both supports at or above the gap. Each entry is an outward-rounded interval containing the minimum W for the **positive** band \(0\le d(z)\le z^{-\gamma}\) on \(z\ge1\). Singleton entries follow analytically from the sum rule and a single pole. The lower endpoints combine the one-sided bound with the rational dual. The upper endpoints use the trial lifts. Full balls are in [256.tsv](evidence/linux-b/256.tsv) and [512.tsv](evidence/linux-b/512.tsv).

| c | γ = 1/4 | γ = 1/2 | γ = 1 |
|---:|---:|---:|---:|
| 2 | 1 | 1 | [2.47132, 3.97931] |
| 3 | 1 | [2.33629, 10.4331] | [20.5980, 35.7410] |
| 5 | [3.22061, 42.0868] | [41.2774, 339.144] | [3860.56, 6748.15] |
| 10 | [433.110, 35941.2] | [193460, 7428242] | [6.37075e9, 1.11633e10] |
| 20 | [2.22862e7, 1.07501e11] | [1.00124e13, 1.42973e16] | [6.98255e22, 1.22802e23] |

### How to read the evidence

[The C++ source](bounds.cpp) stores the two integer parameters h and r for each row. Take \(m=12c,\ t_j=h(j-r/10^6)/(10^6 c),\ z_j=c^2\sinh^2 t_j\), starting at j equal to one. The notation h here means the stored integer. [choose.py](choose.py) was a floating-point design aid. It plays no role in the certificate. For the three unit cases its fallback grid has a weak dual, sometimes even negative. The analytic value 1 supersedes that grid.

| TSV tag | Following fields in order |
|---|---|
| LIMIT | Ball for the expression 1/(8πe) |
| ROW | c, 4γ, one-sided infimum, raw dual lower witness, upper witness, sinc parameter b, raw dual times c² exp(−πc) |
| CUT | c, signed mass of −μ, reconstructed d(3), negative mass of the sine witness, that mass times c² exp(−πc) |

The dual calculation checks node order, coefficient signs, and independent evaluations at three support points. The all-support inequality is the exact alternation argument in PROOF.md. For the γ one trial, the cut integral uses \(f(t)=\sin(2ct)\sinh t/\cosh^3 t\) and multiplier \(\sinh(\pi c)/(\pi c^2)\). Each half-wave has constant sign, so summing the absolute values of its integrals gives the variation. The omitted integral from T onward is bounded by \(1/(2\cosh^2 T)\) before the multiplier. The same bound works with the kernel \(3/(c^2\cosh^2t+3)\) inserted. The code checks mass one and the independent closed expression for d(3) with more than 65 retained relative bits, including at c equal to 20.

## Reproduction and integrity
Check the extracted directory with `shasum -a 256 -c SHA256SUMS`. On a suitable compute machine, run each command separately from the directory containing this file. The scripts use an isolated temporary directory and remove their build outputs. No downloads or prebuilt objects are included.

* `bash replay.sh arb` uses C++17 and FLINT with Arb, MPFR and GMP on the search path. The reference systems used FLINT 3.0.1 (Linux x86-64, two machines) and 3.6.0 (Darwin arm64). If needed, set CPLUS_INCLUDE_PATH and LIBRARY_PATH. The program sets the FLINT thread count to one.
* `bash replay.sh cross` needs Python 3 and mpmath 1.3.0. Set PYTHON to an interpreter path if needed. Keep Python assertions enabled. The check compares the table above against both sets of outward errors.
* `bash replay.sh mutations` needs the same development libraries, a C++ compiler and Python 3. It builds 19 separate executables. The guarded tests check the constant, the scaled dual, and the unit-power floor by independent rearrangements. A coordinated change of both sides of a consistency test could pass.
* `bash replay.sh lean` needs Lean 4.37.1 and a compatible built Mathlib. Set PACKAGES to the absolute path of the package directory containing mathlib and its built dependencies. The release includes the compiler revision, all four sources and the substitution list. The original dependency cache is external. Exact diagnostic wording may depend on the dependency versions.
* The optional design script choose.py uses NumPy and SciPy. Its floating-point scores are excluded from the enclosure argument. Reproduction of the certificates requires only the integers in bounds.cpp.

The earlier unpublished analysis identified by SHA-256 `c491681382723ecd4a41b2355e9fb7f55ed500ab08705e4aa4d27397e77b2143` supplies the slope estimate, a one-sided lower bound, a full-axis rate argument and the sine trial. Its sampled linear program is heuristic. The initial collection of 55 inputs matched manifest digest `d669017d971fcb277d27d7940a7656793274f8a087064a5fb0dbd33d418af2a0`. After corrections, all 55 matched the revised manifest with digest `e3ff745c9a21fd813ef4e691f852e89b1ee1f416c7a11b692894d9b278902615`. This public edition has its own manifest. It uses portable launchers, descriptive system labels and edited notes. The four Lean sources, numerical verifier, six result tables and 29 Lean records retain their verified bytes. Hashes identify content and imply no priority claim.
## Publication checks

The [numeric comparison](evidence/numbers.log) uses the PDF built from the companion source archive. Its [program](check_numbers.py) requires a rebuilt article directory containing manuscript.pdf, manuscript.tex, manuscript.aux, manuscript.bbl and the three figure PDFs under figures. For the reference build we used pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022, REVTeX 4.2e, Palatino and MathPazo. Run pdfLaTeX on manuscript.tex, BibTeX on manuscript and pdfLaTeX twice more. See the [build record](evidence/publication.txt). The included TikZ sources under figures can also be compiled separately with two pdfLaTeX passes each.

For text extraction use Poppler 26.12.0. In the article directory run

```sh
pdftotext -raw manuscript.pdf raw.txt
for fig in strip amplitude bounds; do
    pdftotext -raw "figures/$fig.pdf" "$fig.txt"
done
```

From the companion code directory run `python3 -B check_numbers.py /path/to/article`. Each numeral is a maximal digit string with any decimal components. The program resolves flattened powers of ten in the first table, checks every entry by row and column against both precisions, tests the scaled table against the two endpoints of each rounding ball, and compares the coefficient, inventory, figure text and bibliography. It reconciles the remaining formula constants and generated numbers by multiplicity against the source, equation sequence and cross-references. A permutation in a symbolic formula that preserves these counts could escape this last comparison. The check is an extraction and transcription test, separate from the analytic proofs. Different font encodings or extraction versions may alter the tokenization.
