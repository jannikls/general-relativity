# Efimov scaling of static spin-2 thresholds on near-extremal Kerr and regular throats in quadratic gravity

Jannik Schilling

This companion contains two calculations of the connection problem, two constructions of the regular arcs, a finite-dimensional spectral test, exact tensor calculations and two Lean modules. All paths below start in the extracted ZIP.

## Verify the recorded calculations

Use unoptimized Python 3.12 with SymPy 1.14. Run the following in a fresh extraction. The inventory includes every file except its own manifest. Keep any new files or terminal transcripts outside the extraction.

```sh
python3 -Bu verify.py
```

The program checks the file inventory, source identities and Lean transcript. It rebuilds the angular polynomials, reruns the symbolic calculations, checks the interval records across precisions and platforms, and deliberately corrupts records in memory or temporary copies. It requires no network access. The last line should read `PASS offline verification`. The two main intersection counts are 781 and 901. There are another 365 joint intersections for the warm and high-precision grids. This procedure reads the sign certificates. A fresh evaluation of their analytic tails and signs requires the C++ step below.

* `law/results` contains tab-separated primary intervals, including the 88 vacuum endpoints, 53 solar-scale signs and absolute phases. Values of the form `[c +/- r]` enclose the entire closed interval. An absent center means zero. A plus or minus sign at a test point is certified only when the interval excludes zero.
* `law/bach.py` uses the seed metric. `independent/src/tensor.py` uses the physical metric and the Schouten identity. They check the correction to the second expression in [Eq. (12) of Giacchini and Kolář, v1](https://arxiv.org/abs/2608.09847v1). The comparison concerns the printed equations.
* `band` contains the ground-line checks and the second calculation in `other`. The old five deep matches have different phase labels in the two charts. At mass 2.30 their labels here are 20 through 24. The early scan at labels 0 through 4 uses a sixth bracket for the last ratio. The scan does not prove a global numbering.
* `independent/evidence` includes the second arc, radial, drift and finite tests. In the added `warm-*` records a WARM row gives label, horizon separation, dimensionless temperature, relative displacement and two determinant signs. RATIO gives the temperature ratio divided by its limiting factor, minus one.
* The added `resolved-a.log` and `resolved-b.log` split six masses on arm64. The x86-64 run `resolved-c.log` covers all six. DIRECT gives mass, label, predicted separation E, relative center z, half-width h and the two boundary residuals. The bracket is E times [1+z−h,1+z+h]. The 1152-bit runs use the same refined solver. The wider symmetric windows in the original records constrain magnitudes alone.
* `versions.json` pins the inputs and the two corrected readers. Pairs of source digests give archived and distributed identities in that order. The public source comments clarify the 1/8 angular gap and 0.98 charged disk. Local run paths were removed from the transcripts. The numerical records are retained. The validation changes in `law/limits.patch` are already integrated into `law/verify_all.py`. The diff documents the change to the original reader. It includes the eight additional adversarial examples involving root widths, phase offsets, vacuum and charged data, the separable minimum and contraction tests.
* `independent/evidence/receipts.json` records publication versions, including Arhan Canli's four public preprints of December 25–26, 2026. The literature comparison is in the manuscript.

## Recompute numerical results

The release builds used Clang 18.1.3 with FLINT 3.0.1 on Linux x86-64 and Apple Clang 21 with FLINT 3.6.0 on Darwin arm64. Install the C++17 compiler and development headers and libraries for FLINT with Arb, MPFR and GMP. Use a private writable scratch directory with sufficient space. For example, on a machine configured as above,

```sh
python3 -B reproduce.py warm
python3 -B reproduce.py all > ../numerics.log
```

The runner compiles and executes one solver at a time with a single numerical thread. It removes its temporary build tree. The standard runs use 256 and 512 bits. The double-precision seed proposes initial values and the resolved grid uses 1152 bits. The checker compares the resulting records with either saved configuration, omitting timings, floating-point proposals and run headers. A different library release can change outward rounding and fail the literal comparison. Inspect interval intersections in that case.

| Selectors for reproduce.py | Calculation |
|---|---|
| band, coframe | Primary and independent angular, product and radial tests |
| src, breaker, drift | Connection coefficients, direct brackets, counts, exclusions, drift sign |
| branch, maxwell | Vacuum and charged arcs |
| seed, coarse, charged | Initial guess and all three spectral discretizations |
| arc, radial, driftcheck, finite | Independent continuations, matching and finite matrices |
| warm, resolve | Warm sequence and signed displacements at 66 points |

## Replay the kernel proofs

Use Linux with Lean 4.37.1 and Mathlib revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Start in a separate disposable copy of `formal` with the compiled Mathlib and dependency library directories on LEAN_PATH. Run `bash verify.sh`. The SHA-256 lines cover the proof sources and mutation programs. The unchanged controls must compile. Each of the 14 statements in Tower is changed in two ways. Each of the 28 in NHKN is changed once. All 56 modified proofs must fail. The original transcripts in the numerical folders document earlier runs. The combined run is `formal/proofs.log`.

Lean checks implications of phase hypotheses and specific algebraic and limiting arguments. The analytic input, ball estimates, global completion and continuum spectral question are outside these modules. The low-spin numbers from the finite matrices do not settle a continuum minimum. The separable problem has its own onset. A static sign count alone gives no signed one-loop phase.

## Check the illustrations and printed values

With pdfLaTeX, TikZ, Palatino and mathpazo installed, run `python3 -B make_figures.py --check` to compare all three vector plates and labels byte for byte. The reference build used pdfTeX 1.40.24, TeX Live 2022, UTC and SOURCE_DATE_EPOCH=1798502400. Omit the flag to generate them in a working copy.

Extract the paper sources separately and build manuscript.tex with pdfLaTeX, BibTeX and repeated pdfLaTeX passes. Keep manuscript.aux in that directory. With Poppler pdftotext installed, replace PAPER below with the path to the typeset tree.

```sh
python3 -B print/quantities.py PAPER
python3 -B print/numerals.py PAPER
```

The first command compares table entries and quoted enclosures to numerical evidence. The second matches the PDF text in content order to source digits, resolves references and figure floats, and verifies the entire token map in `print/numerals.csv`. The map includes page numbers, citations, symbols with indices and visible plot labels. It depends on the exact typesetting and text extraction. It tests transcription. The mathematical checks are separate.
