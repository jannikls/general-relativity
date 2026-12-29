# Quadratic quasinormal modes of four-dimensional Kerr black holes

Jannik Schilling

This companion gives the interval data for the forced recurrence at 96 signed spins, the angular comparison for the direct channel and two numerical approaches to the near-extremal limit. The calculation uses mass one, negative time frequency in the Fourier exponential, and the second-order coefficient without a factorial. The mixed source includes both orderings. The total assumes reflection symmetry.

## Run the offline checks

Start in a clean directory containing the extracted files. Use an ordinary Python interpreter with assertions enabled. Python 3.12, python-flint 0.9.0, mpmath 1.3.0 and SymPy 1.14.0 were used for this release. The last package is for symbolic work. With dependencies already installed, only the last command is needed. A new environment belongs outside the extracted tree because the verifier checks its entire inventory.

```sh
python3 -m venv ../kerr-env
. ../kerr-env/bin/activate
python3 -m pip install -r requirements.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
python3 -B replay.py
```

The replay needs no external data, account, sibling project, compiler or network connection. It checks every shipped SHA-256, rejects extra files apart from Python bytecode caches, reads the source integers and verifies the stored paired outputs, widths, interval identities, links, coverage, extrema witnesses, fit signs and sampled residuals. It repeats the Arb transform, target checks, near-ray and pole tests, and all 14 parent confinement tests. Directory iteration can permute the panel indices. The check compares their multiplicities. Recomputed confinement endpoints must agree exactly. The printed floating-point gain can vary in its final digits. The underlying inequality is evaluated with balls before conversion.

The last stages repeat the comparisons with the independent calculations and the digitized paths. The line beginning `PASS offline replay` marks successful completion. The default uses the archived point, finite-system, leading-term and independent solutions. Commands below enable fresh solves.

## Read the data

* `spins.jsonl` has one JSON object per signed spin. The prefixes `Y` and `S` distinguish the spherical and unit spheroidal bases. Suffixes `dir`, `mix` and `total` denote the direct, mixed and summed coefficients. Fields with `psi` use curvature normalization. Each field and the frequency `w` have four closed integer pairs in units of 10^(-34) for real part, imaginary part, modulus and phase in radians. A null phase denotes a vanishing coefficient. `grid.py` reconstructs the signed-spin appendix.
* `records/points` and `records/extra` give the extended calculations, including spheroidal daughters of degrees five and six. `records/curve`, `records/phase` and `records/refine` hold the interior interpolation nodes. `records/targets` contains further witnesses. `chebyshev.csv` gives the interpolants. The transformed abscissa is 4 atanh(a)/log(1999) − 1. The residual bounds in `fit_errors.csv` refer to the tested spins only.
* `records/tubes`, `records/ellipse` and `records/bounded` contain branch and inverse tests. `records/proof` and `records/links` supply the cosine transform and comparisons. `witnesses.csv` records margins for existence of interior extrema and imaginary crossings. Continuous all-spin monotonicity and exact counts of critical points and zeros remain open.
* `fig1.csv`, `fig3.csv` and `independent/digitized.csv` represent separate extractions of the curves in arXiv:2410.14529v3. `calibration.py` checks the 20 direct fit values and the three percentages by rational interval endpoints. The comparison is restricted to that version and channel. The publisher supplement and the authors' raw data have not been compared.
* `records/charts` holds numerical estimates. `records/finite` gives Cartesian intervals in units of 10^(-25) for discrete equations. `near_table.py` reconstructs the finite table. `records/confinement` and `records/leading` use units of 10^(-20) and 10^(-30), respectively. The leading term depends on the matching hypotheses in the paper. The finest numerical agreement does not enclose radial, angular or quadrature truncation errors. The physical retarded-strain identification also remains open.
* `grid_runs.jsonl` contains 96 paired results and five repeat comparisons. For the other 157 jobs the first line of each log retains the job key, historical input digest and output digest. The public logs omit service metadata. Only 62 historical input snapshots could be reconstructed in the original checks. The remaining 95 input digests provide provenance alone. The manifest authenticates the extracted files relative to the distributed checksums. The numerical checks are separate.

## Recompute selected results

Use a second extraction for compilation and data generation. Keep the clean copy for comparisons. The C++20 point solver needs a Unix-like system, Bash, a C++ compiler, FLINT 3 development files, GMP and MPFR, and the address and undefined-behavior sanitizer runtimes. The two project headers are included. Set `CXX` if needed. The paired build also enables signed overflow trapping and checks both smoke outputs. Each run uses one radial thread by default.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
bash build.sh paired
python3 -B regenerate.py --spin 0.95 > ../grid-point.jsonl
python3 -B run.py 0.95 release sanitize > ../extended-point.jsonl
cmp ../extended-point.jsonl records/points/0.95.jsonl
python3 -B charts.py 12-112-22-52 > ../fine.jsonl
python3 -B finite.py 12-96-19-48 > ../finite.jsonl
```

`python3 -B regenerate.py --grid > ../grid.jsonl` performs all 96 paired solves sequentially. This is a substantial computation. It verifies equal binary outputs for each pair and intersection with each stored interval. `extra.py` covers zero and 0.995. Parameter choices and final outward rounding can differ from the original grid. The separate extended-point example includes two additional daughter modes. The chart arguments give the gap exponent, number of coefficients per element, daughter dimension and quadrature order.

For the node solves use `python3 -B curve.py 1` with the appropriate interior index, replacing `curve.py` by `phase.py` for indices 4 through 6 and by `refine.py` for 12. The phase exporter allows extra width for nearly zero daughters. Replay checks the resulting stored intervals. The linear branch files are included in `line`. Commands `python3 -B tubes.py`, `python3 -B ellipse.py 0-7` and `python3 -B bounded.py 0-7` illustrate the tube and panel tests. Panel ranges are half open and cover indices 0 through 99. The remaining matching computations are `match.py`, `throat.py`, `transfer.py`, `transfer.py five`, `leading.py` and `confinement.py`. The transfer calculation uses a single forked worker.

The independent calculation uses a separately constructed frame, a sampled radial polynomial and local series. The first command below repeats all 17 runs. The second runs a single spin without reading the first solver's outputs. The third is optional and needs curl, Poppler and a network connection. It checks the hashes of twelve external PDFs before the relevant comparisons. Changes in a remote PDF can cause this optional check to fail.

```sh
python3 -B independent/compare.py --rebuild
python3 -B independent/compare.py --solve=.95 > ../independent.jsonl
python3 -B independent/compare.py --pdf
```

For the frame algebra, `source_gen.py` writes `direct.txt` and `mixed.txt` in the working copy. These tables store 91,392 and 135,669 monomials. The other four commands check the curvature, the two source sectors and the local metric equations.

```sh
python3 -B source_gen.py
python3 -B qqnm_raw.py
python3 -B qqnm_raw.py 0
python3 -B qqnm_raw.py 1
python3 -B qqnm_raw.py local
```

## Rebuild the figures

Run `python3 -B make_figures.py --check` to generate the three vector PDFs in temporary storage and compare the files and label records byte for byte. Omit `--check` to write the figures in a working copy. The exact-byte check uses pdfTeX 1.40.24 with TeX Live 2022 and the Palatino and mathpazo fonts. Other TeX releases can change PDF bytes.
