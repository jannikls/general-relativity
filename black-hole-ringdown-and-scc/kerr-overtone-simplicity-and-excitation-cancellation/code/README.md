# Real-Axis Simplicity of Four-Dimensional Kerr Gravitational Quadrupole Overtones and Certified Excitation-Factor Cancellation

Jannik Schilling · 30 December 2026

This archive accompanies the preprint. The dimensionless Kerr spin is denoted by a, the black-hole mass is one, and the separated vacuum problem has spin weight −2 and ℓ = m = 2. All verification inputs for the three theorems are included. No download of numerical tables is needed for the proof.

## Reproduce the proof

Verify the archive after extraction. Use a fresh writable copy for calculations. The principal program regenerates four CSVs in place. The commands below assume Python 3.12 with the versions in `requirements.txt`. The release used Python 3.12.0, python-flint 0.9.0 with FLINT 3.6.0 and SymPy 1.14.0. The installed Python package supplies Arb and Acb.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
python3 -B check_bounds.py
```

Require exit status zero and the terminal line `VERIFIED` from the principal program. Use a Python environment with assertions enabled. Running `python3 -O -B verify_all.py` is an intentional negative control and must exit with status 1 before loading the proof modules. The main entry point runs ten worker processes. Different numerical library builds may change final ball formatting. The release runs regenerated all four tables byte for byte.

The main calculation uses no binary floating point in Python for the proof quantities. Decimal strings and integers enter ball or exact arithmetic. The release includes the successful logs and a separate instrumented replay that guards against native float or complex results from division and power. The proof assumes correct interval primitives, bindings, and implementation of the analytic estimates in the paper. It is not a formalization in a proof assistant.

## What is certified

* The eight branches labeled by increasing Schwarzschild damping remain simple and pairwise distinct on [0, 0.999]. The rectangle count covers only [0, 10⁻⁸] on the angular sheet close to 4. No enumeration of the whole spectrum at larger spin, comparison across different angular sectors or extremal limit is claimed.
* The panel counts are 100, 100, 100, 101, 125, 267, 263 and 175. The program checks this vector, all 958 edges including the endpoints, 1223 joins and the 28 pairs on each of 957 common cells. Only the two indicated branches enter the scattering calculation.
* For every spin in [0.895, 0.901] the two moduli are in (6.64, 6.984) and (7.12, 7.608), and the complex sum has modulus in (0.48, 0.804). This is roughly an order of magnitude of cancellation in the stated convention. The ratio varies with spin. The maxima are band maxima. Location brackets allow multiple attaining points.
* The pair attaches to an unordered two-zero domain containing a transverse double pole. The spin test includes the contraction radius 10⁻⁴⁸. The path at fixed real coordinate reaches the domain. The local law describes opposite singular factors and a regular time-weighted sum.

| Landmark | Closed spin enclosure | Strict bounds |
|---|---|---|
| Minimum frequency separation on [0, 0.999] | [0.89690, 0.89693] | (0.06667299, 0.06667303) |
| Projected complex double pole | [0.89766735, 0.89766736] | imaginary part in (0.00863063, 0.00863064) |
| Maximum modulus of B₅ in the band | [0.89894, 0.89897] | (6.98309, 6.98310) |
| Maximum modulus of B₆ in the band | [0.89949, 0.89953] | (7.60766, 7.60767) |

The Teukolsky amplitudes multiply incoming and outgoing waves with radial powers −1 and 3. Use exp(−iωt) and r* = r + 2 log r + o(1). A tortoise shift b multiplies B by exp(−2iωb). In the Lo, Sabani and Cardoso convention b = −2 log 2, giving B_L = exp(4iω log 2) B. With Ω = 2ω, Motohashi's factors are 16 B_L. The older Zhang, Berti and Cardoso tables have the additional multiplier exp[iΩ(1−√(1−a²))]. See the manuscript's Sec. VII and its references to Kubota and Motohashi and to Oshita for the strain convention. The multiplier acts separately at each complex frequency and changes moduli. Neither the cancellation nor the peak locations are asserted for detector strain.

## Reading the data

The following files use no header and contain proposals that are revalidated.

* `path0.csv` through `path7.csv` and `bandpaths.csv` have 17 columns. Columns 1 and 2 give integer spin endpoints in units of 10⁻¹⁰. Columns 3 through 5 give the radial cutoff, inversion and transition index. Columns 6 through 15 give real and imaginary parts of the frequency center, angular center, two spin slopes and angular tilt, in that order. The last two columns give the frequency and angular radii.
* `vertical5.csv` and `vertical6.csv` give two imaginary endpoints in millionths at real spin 0.897667, then the same five pairs and two radii.
* `ep.csv` has one record. The index 265 is a proposal identifier. Spin weight, angular indices, inversion and depth precede the frequency, angular and spin centers as real and imaginary pairs. The record is self-contained. No external catalog enters the proof.

The four tables below have headers. Decimal ball fields retain their radii. Read them with `flint.arb`, without a native floating-point conversion.

| Output | Rows | Spin unit | Role |
|---|---:|---|---|
| `panels.csv` | 957 | 10⁻¹⁰ | Common closed cells, eight frequencies, gap |
| `excitation.csv` | 58 | 10⁻⁶ | Supplied fixed-spin samples in [0.84, 0.96] |
| `bandnodes.csv` | 63 | 10⁻⁷ | 61 regular nodes and two extra phase nodes |
| `continuous.csv` | 600 | 10⁻⁷ | Closed-cell bounds on factors, sums and gap |

## Proof modules

| Section | Programs | Function |
|---|---|---|
| II–IV | `algebra.py`, `core.py` | Symbolic substitutions, recurrences and infinite tail disks |
| V–VI | `models.py`, `chain.py`, `cover.py`, `rectangle.py` | Models with remainder, containment, cover and boundary winding |
| VII–VIII | `points.py`, `samples.py`, `scatter.py` | Infinite-fraction jets, contraction, physical wave normalization, ODE propagation |
| IX | `band.py` | Logarithm bound, phase lift, Newton interpolation and extrema |
| X | `points.py`, `bridge.py`, `algebra.py` | Augmented contraction, vertical continuation and local pole identities |
| XI | `check_bounds.py`, `check_numbers.py` | Readback of tables and verification of printed numerals |

The optional search utilities `build.py`, `propose.py`, `propose_vertical.py` and `make_band.py` can overwrite proposals. They are unnecessary for verification. Run them only in a disposable copy. The figure generator uses midpoints for illustration.

## Additional tests

Run the following from the extraction directory after the main calculation.

```sh
python3 -B symbolic.py
python3 -B second_panels.py
python3 -B second_rect.py
python3 -B second_continuous.py
python3 -B second_bridge.py
python3 -B challenges.py
python3 -B instrument.py
(cd instrumented && python3 -B verify_all.py)
```

These tests share some code with the main calculation. The second panel test uses exact dyadic transport and a separate binomial tail inequality. The rectangle test moves the pivot and counts crossings on four seams. The second band test uses Lagrange interpolation on 2400 subcells with the tighter bounds of Table IV. The bridge test repeats the attachment at 176 bits. The six controls exercise endpoint gaps, wrong labels, angular displacement alone, insufficient depth, coincident frequencies and a logarithm on the wrong sheet. The instrumented version is generated on demand.

## Independent numerical comparison

`independent.py` uses angular matching from the poles and physical-radius integration from both ends. Its numerical outputs at two precisions are in `solver.jsonl`. Rows contain spin, branch, precision index, then pairs for frequency, angular eigenvalue, factor and residual divided by slope. Process completion order can vary. The following commands regenerate and use these midpoint data in a working copy.

```sh
python3 -B independent.py > solver.new
mv solver.new solver.jsonl
python3 -B benchmarks.py
python3 -B double_check.py
python3 -B pointcheck.py
python3 -B endpoint.py
```

The first two programs are numerical controls. The double-point diagnostic evaluates an independently reduced Wronskian at the proposed center. The point checks use the enclosed solver for comparison. Its standard settings reject spin 0.999, outside the sampling range. The endpoint program and `blocked.py` provide a separate one-point interval test with deeper fractions and balanced transfer. The continuation to 0.999 is a separate proof. No band conclusion relies on the endpoint supplement.

The optional external comparison uses the unmodified data archive from [H. Motohashi, Zenodo record 14380191](https://zenodo.org/records/14380191), supplied by the reader. Run `python3 -B compare.py RD.zip` with that data file. This comparison checks the published archive checksum, converts conventions and compares common points. The third-party archive is not redistributed. The comparison results are recorded in `evidence/compare.log`.

## Figures and preprint

Use pdfLaTeX with TikZ and mathpazo installed to regenerate the vector plots with `python3 -B figures.py plots`. The preprint archive already includes the three finished PDF figures. In a separate extraction of the preprint source, run pdfLaTeX on `manuscript.tex`, run BibTeX on `manuscript`, then repeat pdfLaTeX three times. The source fixes the date and removes variable PDF dates and trailer identifiers. Identical PDF bytes depend on using the same TeX distribution, fonts, package versions and engine. The release used pdfTeX 1.40.24 in TeX Live 2022.

With the matching PDF and the preprint sources extracted into a directory named `source`, use `python3 -B check_numbers.py manuscript.pdf source > numerals.tsv`. The check compares default and layout-preserving Poppler extraction per page. Every integer or decimal occurrence is reconciled with the section's source counts, the applicable automatic counters, figure labels or bibliography. Signs, indices and separated powers are visible in the context field. The stored occurrence ledger used Poppler 26.12.0. The numerical readback and independent tests check the physical quantities separately. The ledger by itself tests transcription.

The logs, checksums and ledger cover the released versions. The proof requires no remote service, proof-assistant cache or compiled executable in the archive.
