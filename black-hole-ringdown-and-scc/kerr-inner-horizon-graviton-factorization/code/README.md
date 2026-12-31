# Exact Spin-2 Mode-Flux Factorization and All-Multipole Polar Quantum Graviton Positivity Inside Rotating 4D Kerr Black Holes

Jannik Schilling · 30 December 2026

This supplement accompanies the single-author preprint. The paper gives the analytic proofs. This archive supplies the solver sources, exact input grids, selected numerical records, formal declarations, negative controls and instructions for independent checks. No machine-specific compiler products are required to read the certificates.

## Scope

Classical perturbation coefficients are taken before the late-time limit on the inner Killing horizon at finite advanced time. The comparison assumes smooth null families, a common order-zero normalization and bounded first-order shear. The same moving surface is invariant under simultaneous pullback of the metric and inverse motion of the embedding. For two admissible null families the difference of the rescaled squares is of order |V|. A limit need not exist. The fixed screen gives the false square 289/50 at the equatorial test event, where the actual optical tensor vanishes.

The signed product is an identity of the specified covariance off both thresholds. At positive frequency every open superradiant channel is strictly positive. Elsewhere the product permits a deficit. The integral bounds account for both surviving azimuths, the ordinary frequency measure and every degree. No residual polar loss is assumed. The interpretation as quantum focusing requires all of the following inputs.

* H1 supplies the radiative Unruh state with the Hadamard property in the interior up to the inner horizon.
* H2 supplies a comparison state regular through that horizon, with the symmetric thermal spectrum given in the paper.
* H3 supplies convergence and the interchanges with the horizon limit, subtraction and integration, without additional atoms or contact terms.
* The shear source is identified with the normalized subtracted covariance of Sec. III, including its interference phase, measure and helicity multiplicities. Existence of states alone does not establish this identification.

| Exact rotation | Direct degrees | Lower bound at either pole |
|---|---|---|
| 1/2 | 2–21 | 1.94017 |
| 9/10 | 2–8 | 0.366973 |
| 239/250 | 2–7 | 0.328067 |
| 99/100 | 2–5 | 0.310183 |

The upper bounds on losses do not establish finiteness of the positive part. The five uniform quadrupole subbands include 0.950. Their cutoff-dependent estimates do not determine the complete sum at any generic latitude. The sectoral trapped pocket and the equatorial deficit in Sec. XI remain open. No sign is inferred on a spin interval or for nonlinear evolution.

The invariant angular-momentum result concerns the time-averaged sphere integral with a transported axial field, zero mean quadratic gradient term and sublinear boundary pairing. A passive relabeling preserves geometric divergence. A varied field contributes its own Lie derivative to the strain. The affine rate has one factor 1/(κ|V|). Identifying its mean with the principal-value sum requires further quantum regularity. Only two finite quadrupole bands have physical interval enclosures. There is no certified total torque, sign or invariant local profile.

## Checking the release

Use Python 3.12 with python-flint 0.9.0 and SymPy 1.14.0 for the recorded numerical formatting. Run the following in a fresh extraction. All scripts require assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B replay.py
~~~

The replay checks exact file inventory, the compiler transcript, all 108 numerical records, symbolic identities, an independent frequency grid, the finite angular transforms and ten deliberately incorrect inputs. It compares regenerated text with the stored text. The FLINT library and Python package versions can affect formatting.

* The geometry directory contains the moving-surface test, the earlier mixed-sign bands, latitude checks and numerical controls. Its band columns are spin and frequency endpoints in thousandths, panel count and Gaussian order. The 90 rows of master.csv contain interval columns Gamma and Ev, followed by a separate floating comparator and differences. All 144 available intervals are matched to the logs. Luminosity and angular sample checks are finite tests. In samples.txt the groups identify decimal input families for arithmetic checks, including sensitivity to truncation. No physical bound on omitted modes follows from them.
* The polar directory contains the real-frequency scattering test, direct polar quadrature, loss sums and paired principal values. In bands.txt the columns are spin in thousandths, degree, two frequencies in thousandths, panels and Gaussian order. In modes.txt they are rotation in thousandths, field spin, degree, azimuth and frequency in thousandths. Each MODE record reports signed transmission, smaller row power, full flux, product and relative difference. The sector letters S, M and P respectively indicate superradiance, opposite signs and positive horizon frequencies.
* The checks directory includes separate metric differentiation, polynomial operator division and the second loss grid. The transform directory integrates four checksum-pinned tables of printed angular data on the ideal cosine grid. The Q2 rows use doubled azimuthal indices. This checks decimal arithmetic and finite-cutoff dependence only.
* The proofs directory provides the two Lean files, their compiler transcript and the live mutation driver. The figures directory contains the TikZ source generator. The validation directory provides replay summaries and a complete map of the numerals in the printed paper.

## Regenerating the numerical records

The matrix consists of one Arm system with Apple Clang 21 and FLINT 3.6.0 and two x86-64 systems with Clang 18 and FLINT 3.0.1. Each program ran in release and address/undefined-behavior sanitizer builds at 256 and 512 bits. Leak detection was disabled and the external libraries were prebuilt. Run the following on an appropriate platform, choosing arm64, x86a or x86b as the first argument and an empty sibling directory as the second.

~~~sh
python3 -B recompute.py arm64 ../fresh-results
~~~

Install a C++17 compiler named clang++, FLINT with Arb, GMP and MPFR, including headers. On macOS the build scripts query Homebrew for include and library directories. No OpenMP runtime is needed. The driver performs the band jobs serially and checks one new set against the other two. The shipped logs retain the numerical records and run boundaries. Machine details and timing lines are omitted. Band order can vary between runs. The analytic tail and quadrature hypotheses are explained in the paper and TAIL.md.

## Live proof checks

Use Lean 4.37.1 and Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf, with compiled Mathlib and its dependencies available on LEAN_PATH. In the proofs directory run the following command.

~~~sh
python3 -B run.py
~~~

The script requires the compiler to report exactly the three standard axioms for each declaration. It compiles each altered file and checks that the compiler error is within the affected proof. The first file checks 19 declarations with five rejections. The second checks 14 with twelve rejections, including two distinct attempts to raise the first floor. Failure of these proof attempts concerns the stated premises. The state, geometry, interval code and analytic continuation are outside the formalization.

## Typesetting and print verification

Unpack the separate source archive into a sibling directory named paper. In that directory run pdfLaTeX, BibTeX and three more pdfLaTeX passes on manuscript. The supplied bibliography is also ready for direct pdfLaTeX use. The reference build used TeX Live 2022 with REVTeX 4.2, Palatino, MathPazo, FPL, Latin Modern and microtype. Use a standard full TeX installation. For plot regeneration run figures/draw.py from an empty directory with TikZ and pdfLaTeX available. The static plot PDFs are already in the source archive.

From a separate empty directory with the extracted supplement named supplement and the compiled source named paper as siblings, run the following with Poppler available.

~~~sh
python3 -B ../supplement/validation/numerals.py ../paper
python3 -B ../supplement/validation/claims.py ../paper/manuscript.pdf
~~~

The first command creates print-check. It matches digits in raw extraction order to TeX and bibliography line and column, figure digit offset, automatic counter or cross-reference. Tokens are digit runs with optional dot-separated parts. Signs and mathematical structure can be read in the context field. Superscripts sometimes touch neighboring numbers. The second command checks the reported tables and numerical claims directly against interval records, rational arithmetic and inputs. It distinguishes proposed equatorial targets from certified inequalities. Extraction and byte hashes can vary across toolchains. See validation/typesetting.json for the isolated build results.

The bibliography and the methodological credits are discussed in SOURCES.md.
