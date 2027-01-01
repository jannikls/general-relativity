# Physical-variable Hermitian flux matrices on four-dimensional Kerr–Newman black holes

Jannik Schilling • 1 January 2027

This research companion contains separated radial and angular calculations, kernel-checked algebra, the continuous interval partition, numerical enclosures and the sources of the three figures. Lengths are measured in units of black hole mass. Use the paper for the hypotheses and analytic proofs.

## Reading the results

| Claim | Primary files |
|---|---|
| One-state Hermitian current and angular maps | `general/src/exact.py`, `general/src/independent.py`, `general/reconstruct.py` |
| Angular regular-line implication and Kerr limits | `general/lean/Equator.lean`, `general/lean/KerrLimits.lean` |
| Axisymmetric scalar reduction and bulk algebra | `axis/lean/`, `axis/code/identity.py`, `axis/code/angular.py` |
| Leading inequality and full determinant gaps | `axis/partition.txt`, `axis/code/cover.cpp`, `axis/code/gaps.cpp` |
| Spectral small-charge sign obstruction | `axis/code/exact.cpp` and the three `axis.log` files under `general/results/` |
| Compact forcing diagnostic | `general/forcing.py` and `checks/forcing.log` |
| Horizon comparison and leading multiplier | `general/lean/Geometry.lean`, `Weights.lean` and `WeightGeometry.lean` in the same directory |
| Spectral witnesses and brackets | `general/src/spectrum.py`, `general/src/barriers.py`, `general/records.py` |
| Separated gain and residuals | `general/src/validated.py` and `general/results/*/validated/` |
| Decimal rounding and independent comparison | `general/extend.sh`, `general/shoot.py`, `checks/extended.log`, `checks/shooting.log` |
| Formal proof and negative-test receipts | `formal/` and `checks/filters.log` |
| Publication number inventory | `checks/numbers.txt`, `checks/numbers.tsv` |

The angular spectrum and separated equations are those of [Hintz, Lemma 1 and Eqs. (10)–(16)](https://arxiv.org/abs/2609.33661). [Kubota, Kyutoku and Motohashi, Eq. (4) and Supplement S4](https://arxiv.org/abs/2612.23784) give the charged radial spin maps, the scalar product and its determinant construction. For q = Q², D = 1 − q, C = 3/(2Q), j = aω/D, use the signed variable H = 3(λ − C)/Q, E = λ² − C², x = j(j − m), y = j². The printed principal sheet has Qλ ≥ 0. Polynomial evaluation on the other sheet gives the same conversion. At every m, including zero, the earlier product equals 144ω² + 9N/Q² = 72𝔠/Q² = −9 det B/(Q² Δ⁴). The determinant here is that of a Hermitian pairing on a single state. The independent reconstruction checks this relation by rational polynomial arithmetic.

[Motohashi](https://arxiv.org/abs/2610.10529) treats charge-regular systems and radiation. [Destounis, Sec. III](https://arxiv.org/abs/2612.02618) gives coupled gravitational and electromagnetic flux balance and superradiance. [Dias and Santos, Theorem 9](https://arxiv.org/abs/2612.45420) treat regular local mode bases near zero charge. The enclosed excess reflected fraction uses the separated current. Its equality to reconstructed total radiated power has not been established here. The axisymmetric estimate is a real-frequency outgoing radial bound with additive forcing and a reciprocal trap weight. Causal evolution and a physical radial estimate for all azimuths require further input.

## Reproduction

Verify the archive manifest before running anything. From the extracted root use `shasum -a 256 -c SHA256SUMS`. Each reproduction below assumes a fresh working copy. Generated files may be large and some scripts require that output directories be absent. No compiled libraries or toolchain caches are distributed.

### Formal algebra

On a Linux machine with Bash, GNU awk-compatible tools, Lean 4.37.1 and a prebuilt Mathlib checkout at revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`, export `PACKAGES` as the absolute directory containing Mathlib and its dependency packages. Run `bash prove.sh` at the root. The environment file assumes the usual Elan toolchain location. It only reads the installed packages. The two developments use separate working directories with their own module resolution.

The expected totals are 147 plus 159 theorems with only standard axioms or none, 59 plus 57 statement mutations rejected and 4 plus 6 independent false examples rejected. The valid controls must compile. The changed examples must fail on their own lines. The script creates `receipts`. The reference set is in `formal`. Run `sha256sum -c ../../formal/inputs.sha256` from `general/lean` to verify the additional general proof manifest. The two filters require literal axiom names, matching counts and matching query order. The proof scope is described in the paper. ODE existence, regularity, integration estimates and interval truncation arguments are analytic input.

### Axisymmetric continuous tests

Use C++17 with FLINT 3, MPFR and GMP. From `axis/code` run the following in a fresh copy.

```sh
sh run.sh
bash verify.sh
bash test.sh
python3 -B identity.py
python3 -B angular.py
```

The ordinary run uses one additional standard-library thread for the cover. The release and instrumented comparison in `test.sh` includes an intentional rejection of a damaged acceptance condition after the four clean programs pass. Its final exception is expected. The regression file `midpoints.txt` contains twelve reference midpoint strings for a² = q = 1/4 and κ = 25. Fields give sign, frequency, five times the radius and the normalized potential. These finite checks complement the interval tubes.

The cover file is a preorder forest with one line per root in increasing trap radius. The roots split [2,3] into 16 equal intervals, each times the unit square in a² and reciprocal radius. A, B and C instruct a bisection in the first, second or third coordinate, lower child first. A plus sign denotes a strictly certified leaf. A minus sign denotes a rigorously excluded leaf. The reader evaluates the arithmetic predicate in `cover.cpp` again for every leaf. It rejects missing children, trailing data, invalid classifications and unexpected totals. After `verify.sh` use `./partition 512` to generate the forest on standard output or `./partition 512 ../partition.txt` to verify it. Each replay at either precision gives 42,196 certified leaves and 7,256 excluded leaves from 49,436 splits. Only the leading inequality on the specified cap uses this forest.

### General spectral and scattering calculations

The recorded environments used python-flint 0.9.0 with FLINT 3.6.0, NumPy 2.5.5 or 2.6.0 and, for the additional calculations, SymPy 1.14.0 and mpmath. Set `PY` to an absolute Python interpreter in this environment. Use normal Python with assertions enabled. All twelve programs under `general/src` refuse both optimization modes.

For a new worker copy `general/src` to `src` in an empty directory on the numerical machine. From its parent run `bash src/reproduce.sh worker`. The worker produces both precisions under `evidence`, `validated` and `roots*.dat` with companion logs. The archived runs are labeled `linuxA`, `linuxB` and `arm`. In each of these directories the additional `axis.log` holds the corresponding C++ continuous tests. Repetition does not multiply the size of the parameter grid.

To compare the archived runs or a replacement set, enter `general` and run the following with GNU sed on Linux.

```sh
export PY="$(command -v python3)"
bash tests.sh
```

This runs cross-system comparisons, the independent polynomial record reader, symbolic checks, two extended exports, compact forcing quadrature, complex shooting, auxiliary diagnostic scripts and negative tests. The damaged-row test uses a new directory. Its 512-bit residual of 10⁻⁸⁰ must fail. The reference logs are in `checks`. The auxiliary `flux.py` and `interval_flux.py` calculations are retained for regression only. They do not include the full change-of-basis allowance in the outgoing estimate. Use only `validated.py` for the scattering certificate. For the shorter comparison alone run `bash src/reproduce.sh compare` followed by `"$PY" records.py`.

## Table conventions and interpretation

The first five spectral and root fields are 100a, 100Q, m, 100ω/(mΩ_H) and a zero-based witness slot. Each spectral row then gives an eigenvalue ball, the radial height, N, the normalized constant and a barrier depth. Every grid point has six disjoint witnesses. No global ordering or isolation theorem is inferred. Internal radii were below 1.10 × 10⁻¹⁹. The maximum printed radius is 4.86 × 10⁻¹⁹ with a small additional widening when read back. The root tables store inner lower, inner upper, outer lower and outer upper endpoints. The ordered signs are positive, negative, negative, positive.

The flux inputs are 10a, 10Q, m, 100ω/(mΩ_H) and the sign of the trial branch. The remaining fields give λ, excess reflected fraction, four relative residual bounds, outgoing tail padding and a growth exponent. Each of six runs contains 5,040 spectral balls, 2,352 bracket pairs, 336 synchronous checks, 384 stress cases, 24 fixed trials and 48 interval cases. The last two samples overlap. Fixed trials use dyadic angular midpoints. The interval pass recomputes spectral witnesses at higher angular order. All four residuals must contain zero and meet the size tests.

The benchmark row is `9 4 2 95 1` in `validated/interval512.dat`. Its 55-place center is 0.3160553225663965834302212599062760618894627983916097068 with radius 2.30 × 10⁻⁵⁶. The longer output in `checks/extended.log` certifies rounding to 0.31605532256639658343022125990627606188946279839160970682. Shooting is a non-interval comparison and has no certified terminal error.

## Figures and publication checks

From the extracted root run `python3 -B figures.py` followed by `pdflatex radial.tex`, `pdflatex barrier.tex` and `pdflatex gain.tex` with TikZ and mathpazo installed. These figures use analytic curves, diagnostic quadrature and the archived 512-bit scattering records. The gain plot represents opposite azimuthal pairs once.

The number inventory records the locations of digit spans in the raw text extraction of the published PDF. Line and column indices start at one on each page. Adjacent superscripts may merge with the base in plain text. Commas and signs delimit spans. Compound decimal identifiers remain together. Numerical claims were checked against regenerated records, exact calculations and their stated rounding rules. Formula literals were compared to the derivations or programs. Citations, page and equation labels and plot annotations are also counted. This inventory measures transcription coverage. It is not a formal proof of every equation.

AI Assistance Disclosure. Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.

