# Stress histories, Gowdy waves and classical backreaction in four-dimensional massive Einstein–Klein–Gordon spacetimes

Jannik Schilling · December 31, 2026

This deposit accompanies the paper in `paper/`. The two-component inverse assumes a smooth admissible marked history, fixed gravitational data and zero Killing twists. The experiments compare strictly classical evolutions at equal orbit area. All numerical tables contain finite-resolution data. The tests give no interval enclosure of continuum error. The large-time nonlinear conclusion depends on the norm hypothesis in Theorem 2.

## Reproduce the calculations

Use CPython 3.12 with the versions in `requirements.txt`. A virtual environment is convenient. From the unpacked directory run

```sh
shasum -a 256 -c CHECKSUMS.sha256
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B -W error reproduce.py
```

The runner uses fresh temporary directories, invokes seven programs with assertions enabled, and checks each regenerated CSV against its saved table. It needs no external data, previous outputs or network calls during the calculation. It removes its scratch workspace on exit. The reference package versions include the SciPy release whose internal DOP853 coefficients are used by the stencil solver. The repeat calculation recorded in `replication.log` used Python 3.12.3 on x86-64 Linux. The primary numerical tables from the stencil runs used Python 3.12.0. The independent Fourier tables were reproduced using Python 3.12.15. Platform arithmetic can change roundoff diagnostics. `reproduce.py` spells out absolute and relative tolerances and independently checks the primary ratios. Its checks are tests of reproducibility across environments.

To retain outputs, work in a disposable copy of the unpacked directory and run the following commands there. These replace numerical tables in that copy.

```sh
(cd replay && python3 -B -W error verify_all.py)
python3 -B -W error verify_4d_ekg.py
python3 -B -W error gowdy_check.py
python3 -B -W error independent_pde.py
python3 -B -W error refine.py
python3 -B -W error predict.py
python3 -B -W error rates_check.py
```

## Interpretation and coordinates

Use 8πG = 1, signature (−,+,+,+), zero shift, area s = 1 + t and a marked circle of length 12. The physical scalar and its velocity are multiplied by √(8πG) to get the normalized variables. Initial displacement is zero and the initial longitudinal scale and coordinate speed are one. For n pulses the velocity is the signed sum of (0.53 − 0.063 i) exp[−2.8 z²/(1 − z²)] on |z| < 1 and zero elsewhere, with i from 0 to n − 1. Here z is signed periodic distance from 12 i/n divided by 5.4/n. The order for n = 3 is +++, ++−, +−+, +−− with probabilities (1,2,3,4)/10. For n = 2 use ++, +− with probabilities (1,2)/3. Data files use zero-based branch indices. The common geometry is labeled sc. Its fields evolve anew on that geometry. In the wave experiment the two individual sign choices are compared without averaging, with the nongeodesic shape data in Sec. VI.

At the point probe x = 1.5, B denotes the probability mean of separate squared orbit expansions divided by the common squared expansion. Kratio uses the Kretschmann contraction in the same order. Events have the listed t and area 1 + t. The coordinate integral and label sweeps use all x at the stated time. Steps in the long Fourier tables are steps per unit time. The short check in `replay/independent.csv` records total steps.

## Code and evidence

- `replay/verify_massive_ekg.py` computes four-dimensional identities with symbolic functions. `verify_4d_ekg.py` independently uses rational jet derivations, both bivector contractions, all Einstein and stress entries and the divergence. See `symbolic.log` and `curvature.txt`.
- `replay/coupled_pde.py` evolves the two fluxes using centered order-16 differences and fixed-step DOP853. `replay/verify_all.py` drives the production checks and tables. `replay/massive_benchmark.py` implements the doublet and `replay/rates.py` computes the mode brackets. The reference run is recorded in `replay/verification.log`.
- `independent_pde.py` evolves direct velocities by real Fourier differentiation and classical RK4. It has no production imports. It tests momentum at full steps and metric derivatives at integer times. `refine.py` runs the final refinement and uses the stencil templates only for the subsequent comparison. See `independent.log`, `refine.log` and the second platform's `alternate.log`. The latter illustrates sensitivity of the geometric contraction to second differences. Sec. VIII reports the original coarse misses and the revised scale-aware test.
- `gowdy_check.py` stores the two covariant diagonal records for an independent inverse at two rates with prescribed wave data. The maximum final errors and the zero-mass control are in `gowdy.log`.
- `predict.py` reconstructs the scheduled matrix, checks sensitivity and predicts withheld measurements under both weight orders. `rates_check.py` uses compact-support quadrature, the damped mode equation and a Parseval remainder. See `predict.log` and `rates_check.log`.

| Numerical tables | Contents |
|---|---|
| `replay/bessel.csv`, `replay/doublet.csv`, `replay/independent.csv` | Massless modes, positive-mass doublet and short time refinement |
| `replay/comparison.csv`, `replay/branches.csv` | Weighted and separate observables at the probe, extrema and logarithms |
| `replay/convergence.csv` | Maximum changes on common labels and residuals. The kind field distinguishes joint, time-only and space-only refinements |
| `replay/inverse.csv`, `replay/massless.csv`, `replay/rates.csv` | Rank, massless controls and small-amplitude slopes |
| `independent.csv`, `fine.csv` | Fourier runs, including the long unit-mass refinement |
| `wave.csv`, `slice.csv` | Wave differences at t = 8 and complete three-pulse unit-mass slice at t = 96 with branch curvatures |
| `dictionary.csv`, `contrasts.csv`, `predictions.csv` | Fourier templates, stencil offset and contrasts, predicted and target angular means with weight fits |

In the Fourier tables th_avg and th_sc denote squared expansion. K_avg and K_sc denote the Kretschmann scalar, Jensen is the nonnegative logarithmic term and delta is the mean logarithm minus its common value. The field gap and minimum speed are spatial diagnostics. The words lower and upper in the rate tables refer to analytic tail estimates evaluated with floating-point inputs.

## Paper and numerical trace

The seven files in `paper/` are the source submission. A TeX installation with REVTeX 4.2, Palatino and Pazo fonts is required. The date and PDF identifier settings allow repeated builds with the same toolchain. The comparison builds used pdfTeX 1.40.24 and TeX Live 2022.

```sh
(cd paper && pdflatex -halt-on-error manuscript.tex && bibtex manuscript && pdflatex -halt-on-error manuscript.tex && pdflatex -halt-on-error manuscript.tex && pdflatex -halt-on-error manuscript.tex)
pdftotext -layout paper/manuscript.pdf extracted.txt
python3 -B -W error check_numbers.py extracted.txt paper
```

The archived text extraction is in `records/layout.txt`. Its line and column locations use Poppler 26.12.0. For a check independent of local typesetting and extraction versions, run

```sh
python3 -B -W error check_numbers.py records/layout.txt paper
```

The checker derives numerical expectations from the CSVs and logs, checks signs, scale factors, rounding directions, table rows and scientific exponents, and compares a location-by-location register with `records/numbers.csv`. The regular expression counts each sequence of digits with an optional decimal part, including powers, labels and citations. The register distinguishes measured quantities from inputs and structural numerals. Structural checks concern notation, protocol values and numbering. They do not prove the mathematical text. Superscripts and subscripts in plain text can be joined to adjacent digits. The PDF is the typeset reference. Bibliographic links are in `paper/references.bib`.

To regenerate the three vector plots from the saved numerical tables without repeating the PDE solves, use a fresh output directory.

```sh
mkdir plots
(cd plots && python3 -B ../figures.py)
```

The drawing program uses only the Python standard library and pdfLaTeX. The plots contain paths and embedded type. All source arrays are included in this deposit.
