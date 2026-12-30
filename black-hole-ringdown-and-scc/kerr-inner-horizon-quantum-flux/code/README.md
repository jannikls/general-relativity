# Certified all-mode bounds and colatitude sign changes for the inner-horizon quantum flux on eternal Kerr

**Jannik Schilling**

This companion contains the mathematical supplement, integer interval data, reduction programs, inclusion algorithms, formal sources and figure generator. The primary object is the stationary subtracted scalar mode sum defined in [DERIVATION](supplement/DERIVATION.md). Both horizon banks enter the Unruh data. Fluxes in the data tables use units of ℏ/M⁴. Multiply by one million to compare with the main results table.

| Dimensionless spin | Sign of pole | Equatorial lower bound in table units | Open northern bracket |
|---|---|---:|---|
| 0.90 | negative | 143.2775450 | 45° to 60° |
| 0.95 | negative | 56.9123885 | 30° to 45° |
| 0.99 | negative | 16.3794024 | 0° to 15° |

Each interval contains at least one sign change. The certificates give neither the number of roots nor a zero curve as a function of spin. A separate calculation at the pole gives the open spin interval (0.8619698595246, 0.86196985952495).

## Offline replay

Use Python 3.12 with the versions in `requirements.txt`. Install the packages in a separate environment. Run from the extracted directory with assertions enabled.

```sh
python3 -m pip install -r requirements.txt
python3 -B replay.py
```

With the dependencies installed, the second command operates without a network connection. It checks the SHA-256 inventory, tail inequalities, metric identities, exact polar conversions, interval summations, completeness of the listed meshes and endpoint comparisons. It also checks the correspondence between integer data and the Lean files. The manifest covers every distributed file except itself. A separate check is `shasum -a 256 -c SHA256SUMS`.

### Reading the evidence

* [partial.tsv](data/partial.tsv) contains the cumulative integral through each cutoff from zero to five and its axisymmetric part. [modes.tsv](data/modes.tsv) contains the signed higher-degree band integrals. [totals.tsv](data/totals.tsv) sums the latter. The input files low.jsonl and bands.jsonl encode triples of program name, argument and rows. Each integral row identifies spin, degree, signed azimuth, base cell, dyadic index, depth, interpolation order and leaf count. Signed pairs in units of 10⁻²³ follow in angle order 0°, 30°, 45°, 60°, 90°, followed by diagnostics. Band headers specify window endpoints. The replay intersects the two interval sums on each clipped base cell.
* [positive.tsv](data/positive.tsv) gives nine strict lower bounds. The omitted negative part costs at most the sum of an outer allowance and a trace bound. [brackets.tsv](data/brackets.tsv) supplies two negative endpoints and the additional 15° lower endpoint. At the two negative endpoints sum both gain columns for an absolute cap. At 15° include all orders from degree six in the loss, multiplying the finite radial and angular factors. A blank upper entry denotes a one-sided result. The 15° integral rows have one angular column. The paired hull with one extra integer unit on each side per signed label gives [fifteen.tsv](data/fifteen.tsv).
* The three polar input tables in [axis](axis) use space-separated fields. The first interval gives the normalized polar integral in units of 10⁻³². [POLAR](supplement/POLAR.md) specifies meshes, rescaling and remainder allowances. The grid, paired and refine files respectively cover the last two spins, the first spin and the two spin-bracket endpoints.
* [costs.py](costs.py) reduces both precisions of gain, trace and loss using integer upper endpoints. The outer tables contain ball bounds at each precision. [alternative.py](alternative.py) recomputes all twelve off-axis sign budgets directly from these witnesses with Python-FLINT. It uses closed geometric moments, the full trigonometric weights at the standard angles and the supplied sharper angular factors at 15°. [independent.cpp](src/independent.cpp) also checks the three brackets, including a separate angular estimate at 15°. Its compact integer input in data/independent.txt includes the larger cost components from repeated evaluations. The implementations share scattering data.
* The literature comparisons in the discussion are diagnostics. At spin 0.90, two floating quadratures with 24 and 32 nodes per panel, widths 0.1 and 0.05 and relative tolerances 10⁻¹³ and 3 × 10⁻¹⁴ gave −2.323817858131 and −2.323817858109 in table units. At spin 0.95 the finite-degree estimate near 35.8° used cutoff 11. No comparison value enters a certificate.

## Recomputing enclosures

A C++20 compiler and development headers and libraries for FLINT 3, GMP with C++ support, and MPFR are required. The tested build used FLINT 3.6.0. Set CXX, CPPFLAGS and LDFLAGS for a nonstandard installation. The driver compiles in a temporary directory, with floating-point contraction disabled.

```sh
python3 -B recompute.py
python3 -B recompute.py --only independent
python3 -B recompute.py --full
```

The first command reevaluates the complete gain, trace, loss and outer grids, probes the scattering formula, checks the independent reduction and samples each family of finite integrations. The second isolates the independent endpoint calculation. The last also requests every finite integration job, including the three polar meshes, and can be very expensive. Use `--only` with low, bands, fifteen or axis to select a family. Each worker accepts one quoted job argument. The full driver compares fresh interval enclosures with the archived intervals. Positive majorants can differ across platforms. The driver checks their sizes and reruns the cap tests. Different adaptive subdivisions may require a separate comparison at the base-cell level.

The offline result takes the recorded interval inclusions as inputs. Full numerical validity requires the written inclusion arguments, the implementation, the compiler and the arithmetic libraries. Neither agreement between two precisions nor a leaf count by itself proves an enclosure.

## Formal layer

The [Lean sources](lean) pin Lean and Mathlib 4.37.1. In a separate Lean environment with the pinned dependencies built, run `bash check.sh` from that directory. The script compiles and kernel-replays FluxCore, Loss, BandData, EndpointData and Crossings in that order. Check.lean prints the axiom dependencies of the 183 named theorems. The script is separate from the Python replay.

The formal layer checks finite arithmetic and implications from explicit hypotheses, including integral decompositions and continuity arguments. The real and complex estimates, the inclusion of the Kerr integrals in the integer witnesses, the interior analyticity argument for an odd-order zero and the local Hadamard limit remain written mathematics.

## Mathematical supplement

| Subject | Chapters in reading order |
|---|---|
| Modes and finite quadrature | [Derivation](supplement/DERIVATION.md), [Panels](supplement/PANELS.md), [Infrared](supplement/IR.md), [Signed bands](supplement/BANDS.md) |
| Convergence | [Angular](supplement/ANGULAR.md), [Middle](supplement/MIDDLE.md), [Ellipse](supplement/ELLIPSE.md), [Ultraviolet](supplement/UV.md), [Regularity](supplement/REGULARITY.md) |
| Costs at finite cutoffs | [Exterior barrier](supplement/SMALLQ.md), [Current](supplement/CURRENT.md), [Absolute bound](supplement/GAIN.md) |
| Polar specializations | [Polar](supplement/POLAR.md), [Flux](supplement/FLUX.md), [Tails](supplement/TAILS.md), [Negative](supplement/NEGATIVE.md), [Pole](supplement/POLE.md) |
| Conditional local identification | [Characteristic data](supplement/ADVANCED.md), [Interior](supplement/INTERIOR.md), [Local angular integration](supplement/NORMAL.md), [Matching](supplement/MATCHING.md) |

The final group uses open-state, wave propagation, microlocal and local subtraction hypotheses. The all-mode bounds stand independently of that group. The result concerns one scalar component on approach from the open Kerr interior.

## Figures

Run `python3 -B make_figures.py` in a working copy with pdfLaTeX, TikZ, Palatino and mathpazo installed. It reads the tables and writes the three PDF figures and a label inventory. Use `--check` to compare the generated bytes in the original TeX environment. Other TeX versions can change the bytes.
