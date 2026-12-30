# Uniform gauge-singlet gap in SU(2) matrix mechanics

Jannik Schilling · 30 December 2026 · [Manuscript](manuscript.pdf) · [TeX](manuscript.tex) · [Proof boundary](SCOPE.md) · [Tests](BREAKER.md)

For every integer \(N\ge2\) and \(g>0\), the computer-assisted lower bound is
\[
  E_1-E_0\ \ge\ \frac{11}{10}(N-1)^{1/3}g^{2/3}.
\]
This is finite bosonic matrix quantum mechanics with fixed colour. The first excitation ranges over all flavour types in the simultaneous colour-singlet space. There is no continuum Yang–Mills or Clay implication.

| Matrix count | Certified coefficient | Method |
|---|---:|---|
| 2 | 1.139 | Two columns, all quartics |
| 3 | 1.100 | Full quartic exclusion including products on two rows |
| 4–6 | 1.100 | Scalar, rank-two and rank-four exclusions |
| 7–21 | 1.100 | Scalar and rank-two quartics |
| 22–28 | 1.100 | Quadratics |
| 29–39 | 1.112 | Quadratics |
| 40–60 | 1.121 | Quadratics |
| Every finite count ≥61 | 1.100 | Analytic comparison with a sixth-moment residual |

The odd bottom equals the shifted ground at the same physical coupling. The paper gives a proof and credits Shmalo and Brezov. For the even comparison, averaging the product tests over colour permits extra orthogonality constraints. This avoids numerical overlap quadrature. A projected residual calculation recovers all but one dimension. The manuscript also gives nine strict upper checks. Lean verifies selected algebra and the abstract conditional argument. It does not construct the physical spectral objects.

## Two checks on the comparison

For two distinct rows \(X,Z\) of \(Y\), average in colour at fixed \(M=Y^\top Y\). Conditioning on the first unit direction gives the second direction covariance equal to half the orthogonal projection onto its complement. Hence
\[
 \langle X_i X_j Z_k Z_l\rangle
 = (4 M_{ij}M_{kl}-M_{ik}M_{jl}-M_{il}M_{jk})/30.
\]
At three matrices the removed quartics span all Gram quadratics. This excludes every such two-row product after harmonic contraction. At four the corresponding dimensions are 45 and 55. The proof leaves the two-row floor uncorrected there and above.

The tightest even comparison is at five. The scale is exactly \(1/2\), and \(G+2A-B_0=(3361213+2\cdot5050885)/(2\cdot10^6)-45/8=1.1064915\) on the lower trials. Its excess over \(1.106\) is exactly \(983/2000000\). This is room in a sufficient inequality.

## Two matrices

Theorem 2 gives the additional strict enclosure \(1.2441455<(E_1-E_0)/F<1.2441503\). The [disk calculation](checks/two.py) constructs its own trial polynomials and uses the same verified complement estimate. It is wider than the external two-column interval in Hexagon 2612.05550v1. Neither Hexagon interval is a spectral premise.

## Reproduction

Unpack the ZIP in an empty directory. Keep generated files outside the unpacked tree. The manifest covers every file except itself. Run Python with assertions and use the option shown to avoid writing bytecode.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py --receipts-only
python3 -B verify_all.py --compiled --mutations
~~~

The first Python command needs only the Python standard library. The second runs the full exact calculations, the independent checks and both release builds. The checks run offline. No external repositories or SSH aliases are needed. Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0 were used for the combined replay. For the compiled path provide a C++20 Clang compiler, FLINT 3 with Arb headers, MPFR, GMP and GMPXX. On macOS the command adds the Apple Silicon Homebrew include and library directories. The two programs run sequentially with one FLINT thread.

| Command option | Work |
|---|---|
| No option | Validate the seal, printed tables, archived logs, axiom and mutation reports, then recompute the comparisons, moment identities, rational matrix signs, independent axis and disk checks in Python |
| --compiled | Also build both C++ implementations and compare the numerical output at 256 and 512 bits |
| --sanitize | Include release and ASan/UBSan builds with signed overflow traps |
| --mutations | Test three freshly sealed changes to the prior column and the fifth and sixth moments, in private disposable copies |
| --papers | Also fetch and hash the five external sources listed in evidence/sources.json using curl. This optional step needs network access |

The [second numerical implementation](checks/independent.cpp) reads the same trials and printed moments, uses another radial grid and sorts product sums. The [axis calculation](checks/axis.py) tests the witnesses without the Fischer contraction. Numerical reports retain platform, compiler flags, versions and input digests. Machine names are replaced by short labels. Each reported private working directory was removed and its absence checked.

### Lean

Lean is a separate optional replay. Install Lean 4.37.1 and build Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf with its pinned dependencies. Set the environment variable MATHLIB_PACKAGES to the absolute path of the Lake packages directory containing the built mathlib checkout and sibling dependencies. From the maintained source tree run

~~~sh
python3 -B lean/replay.py
~~~

The runner uses a fresh temporary directory, the pinned toolchain and two Lean threads. It rebuilds the three clean modules, checks axiom reports, recompiles unchanged proof controls and requires diagnostics inside the 68 modified declarations. It also checks five [separate lemmas](checks/Boundary.lean) and traces the dependencies of the conditional result. See [the scope note](SCOPE.md) before interpreting the logs. The default certificate verifier checks the stored receipts without executing Lean.

### Manuscript and figures

The manuscript sources are the same as in the submission archive. The reference build uses TeX Live 2022, pdfTeX 1.40.24, BibTeX 0.99d, REVTeX 4.2, Palatino and mathpazo with the standard font maps, TikZ and Poppler. Provide the TeX Live palatino and mathpazo font collections in addition to the basic installation. TeX and Poppler versions can affect byte comparisons and extraction order. The PDF and all three vector plots are supplied.

~~~sh
python3 -B typeset.py
~~~

This regenerates the plots, compiles in two separate empty trees, compares the bibliography and PDF bytes, rejects final log warnings, bad boxes, missing glyphs, raster images and unembedded fonts, and reproduces the numeric ledger. To regenerate plots alone pass a separate output directory to figures.py.

The ledger in evidence/numbers.json uses Poppler raw text. It treats maximal digit sequences with optional decimal components as tokens, including indices, dates and running page numbers. Five additional disposable TeX passes change each printable source digit, then encode its unique position in four decimal places. Each PDF digit must recover exactly one source position with matching value, or belong to an independently rebuilt figure or a checked counter. Figure digits match the standalone vector files in order. Equation, theorem, cross-reference, citation, bibliography and appendix counters are reconciled with TeX source and auxiliary labels. Page numbers are checked per page. The records give page, token, and origin. Manuscript and bibliography origins contain a one-based line and column. Plot origins specify a one-based digit offset. This checks transcription and typesetting. Mathematical checks of the data are separate.

### Changes incorporated

The two-matrix case uses the maximum with the even floor for the absent odd argument. The printed prior column is pinned to the cited revision and all ten printed moment rows are compared to symbolic identities. A distinct change to the outside-energy premise of traceFill replaces a repeated weight change in the supplementary tests. The proof modules are unchanged. The portable package reads the final manuscript, carries the proofs of the exact bands and the two-matrix instantiation, and requires no private source tree.


## Certificate format

* [trials](cert/trials) starts with 205 triples \(M,j,10^6\lambda\), then a zero triple. Each of the next 59 lines gives \(N,100w,x,h,1000\delta,q,s_0,s_2,s_4,a,b\). The shift and ground gain are in thousandths. The last two integers give the separate upper tests in ten-thousandths or both zero. The low weight \(q\) is one or two.
* [witnesses](cert/witnesses) contains 279 lines of signed integer coordinates. Process rows in order. Within a row take scalar residual directions, the ground direction, the optional scalar Temple direction, rank-two residual directions, the optional tensor upper direction, then the optional rank-four residual direction. The basis order is increasing weight, lexicographic mark tuple, increasing determinant exponent, increasing \(U\) exponent. The power of \(S\) is determined. Coordinates use the standard normal scale. [rational.py](cert/rational.py) can regenerate these with `--generate` on a disposable copy. The verifier checks the supplied integers exactly and does not rely on how they were found.
* [gap.log](evidence/gap.log) records the node label and terminal index for each of the two energies, then the moment check and finite rows. Each row gives \(N,1000\kappa_N\), the four offsets \(L_r,L_a,L_b,\lambda_o\) above \(B_0\) in units of \(10^{-10}\) with error below one such unit, the three residual counts, a ground count and \(a,b\). A dash denotes the absent odd sector. The two varying header lines are reconstructed by the verifier from precision and FLINT version.
* [slack.csv](evidence/slack.csv) lists every finite comparison, its minimizing block and the excess over the required offset with both endpoints in units of \(10^{-14}\). The endpoints coincide at five matrices. Elsewhere the independent implementation gives the rounded integer with error strictly below one unit. The block labels match the radial, marked and remaining terms in the paper. These are comparison slacks and do not enclose the physical gap.
* [sources.json](evidence/sources.json) lists byte counts and SHA-256 digests for the external comparisons. The Hexagon identifiers are local to Hexagon. The Brezov identifier is an arXiv identifier.
* The [manifest](SHA256SUMS) covers all files apart from itself.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
