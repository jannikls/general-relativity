# Confining transitions and blue primordial tensors

Jannik Schilling · 31 December 2026

Companion to *Testing Four-Dimensional SU(N) Confining Phase Transitions and Blue-Tilted Primordial Tensor Spectra Against Public NANOGrav 15-Year and LVK O4a Data*.

## Read the results

The main likelihood multiplies 14 HD-only marginals of a 30-mode release at the model predictions in log residual amplitude. External cuts leave rejected points at zero weight in the original prior. The bands are individual central 95% diagnostics. They have no joint coverage interpretation. The hard cutoff is a phenomenological choice. In the pressureless model five natural logarithms of frequency correspond to ten expansion e-folds.

* [Primary evidence](results/evidence.csv) gives 166 comparisons across 18 models. Differences reference the fixed and free controls within the same data selection. The effective count describes concentration of integration weights. [Per-rank results](results/rank.csv) normalize within a given model. [Summary](results/summary.json) retains initial and refined estimates. Conditioning on finite values there includes the KDE upper-support test.
* [Independent quadrature](receipts/integration.txt) gives the free-to-fixed factor 5.78767, the fixed-slope amplitude quantiles and the higher-precision visible sound factor 1.2922. The independent power-limited MD integral gives ln Z about −13.17. Compare the original −13.1453 and [paired sampling results](receipts/paired.txt). The different numerical estimates are retained separately.
* [Frequency conversion and bands](results/frequencies.csv) use Hz and dimensionless energy. Suffixes are probabilities in thousandths. [Lattice inputs](results/lattice.csv) contain equilibrium data and duration parameters. N = 30 is an extrapolation.
* [Coordinates](results/fits.json) are in the order returned by bounds in [model.py](src/model.py). A stored rank is a zero-based array index, ignored on unranked models. [Per-bin scores](results/bin_scores.csv) use those coordinates. [Posterior triplets](results/posterior.json) are resampled 5th, 50th and 95th percentiles. For the precise fixed-slope amplitude use [the edge-centered cumulative calculation](results/checks.json) or independent quadrature. A cumulative sum through a cell is assigned to its right edge.
* [Window examples](results/window.json) give endpoints in r with the lower endpoint included and the upper excluded. A null result denotes the empty set. P1 additionally requires edge power below unity. In the native certificate cases 0, 1 and 2 correspond to the hard, lower-power MD and higher-power MD examples, respectively.

## Integrity and data rights

Run from the root of a fresh extraction. Python 3.12 is sufficient for the first check. The manifest covers every file except itself. The check compares source hashes and numerical receipts and requires an intact file inventory. It does not rerun the proofs or integrations.

```sh
python3 -B src/verify.py
shasum -a 256 -c SHA256SUMS
```

[Products](data/products.json) specifies the versions and the seven live byte matches. [All 23 sources](data/sources.json) have download URLs, effective URLs, lengths and SHA-256 digests. Times record file acquisition. [Literature metadata](receipts/literature.txt) records live arXiv titles, bylines, submission dates and available DOIs. For long lists the first three names and author count are retained. The linked bibliography in the manuscript gives the citations.

The numerical inputs are the [NANOGrav Collaboration HD and CP release v2.0.0](https://zenodo.org/records/21844115), the [LVK historical slope arrays](https://dcc.ligo.org/LIGO-G2502630/public) and two [Saikawa–Shirai ancillary tables](https://arxiv.org/abs/1803.01038). The [revised comparison](https://dcc.ligo.org/public/0207/P2600217/010/O4bc1_Isotropic.pdf#page=19) uses Table IV. Credit for the observations belongs to the collaborations. See Agazie et al. (2306.16213), Lamb, Taylor and van Haasteren (2303.15442) and Afzal et al. (2306.16219) for the observation, spectral refitting and prior new-physics analysis.

No original data archive, third-party paper, compiled program or proof dependency is redistributed. Download into a working copy. A changed response at an unversioned URL is rejected before promotion. Preserve the pins and obtain the matching edition if the provider changes its files.

## Numerical replay

Use separate disposable copies for regenerations. Reproduction writes output files and replaces derived tables. A tested Linux environment used Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Use curl and a little-endian binary64 platform. Keep assertions enabled. Set numerical library worker counts to one as in the driver.

```sh
python3 -B src/fetch.py
python3 -B src/window.py --at 2.25 1.2
python3 -B src/window.py --at 1.10 0.70 --md --cap 0.226
python3 -B src/science.py
```

The default fetch verifies or requests only the five numerical files. The optional argument `--all` includes the contextual publications. The independent calculation reads only the numerical inputs. Its different proposals, moment estimates and transfer integration are documented in the manuscript.

For full primary regeneration use `bash src/reproduce.sh`. This includes the Python Arb replay, both window grids, three sequential sampling batches with one worker each, the refinements, collection, numerical checks and the paired MD diagnostic. The initial nets, optimization files, posterior draws and window grids are regenerated from seeds. [Regeneration differences](receipts/regeneration.txt) use absolute deviations divided by the greater of one and the magnitude of the reference value. Optimizer results can differ across platforms. [Controls](receipts/controls.txt) summarize the development tests, including the original integrity and plotting entry points. The public verification and vector plotting programs are supplied here.

## Independent interval and theorem checks

The Python interval calculation uses 192-bit balls. The native checker uses C++17, FLINT with Arb headers, MPFR and GMP. It runs one standard C++ thread. With the numerical inputs present use the following in a working copy.

```sh
mkdir -p out
python3 -B src/arb.py repeat
cmp out/arb_repeat.json results/arb_reference.json
bash src/interval.sh
cmp release.out receipts/interval.txt
```

The native script builds release and ASan plus UBSan executables. It checks matching output and rejection of a deliberately corrupted temporary frequency buffer. Only the buffer is changed. The reference digest in [build receipts](receipts/builds.txt) covers the output. Different arithmetic library versions can alter printed radii. The libraries themselves were not sanitizer builds. The ambient arithmetic is shared between the two independent programs.

Use Lean 4.37.1 with the corresponding prebuilt Mathlib import paths on LEAN_PATH. The checked Mathlib revision was 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. With lean and python3 on PATH, run `bash src/proofs.sh` in a clean working copy. LEAN may specify the Lean executable. The driver requires the ten clean axiom reports and exercises 18 live source mutations. [Proof receipts](receipts/lean.txt) contain the clean axiom sets and selected failure diagnostics of the altered files. The proofs concern conditional real inequalities. Thermal history, data authenticity, statistical coverage and the integrals lie outside that formalization.

## Typesetting and numeric reconciliation

The accompanying TeX source archive uses pdfLaTeX with REVTeX 4.2, mathpazo, Palatino and standard AMS packages. The supplied bibliography can be used directly, or regenerated with BibTeX after the first pass. The tested toolchain was TeX Live 2022. The three vector PDFs use no image assets. Running `python3 -B src/plots.py` from this archive followed by pdfLaTeX on bands.tex, duration.tex and window.tex regenerates them from the compact records.

Use a separate extraction for the following checks, with the manuscript and its TeX source available. Replace the sample directory with the path to the manuscript files.

```sh
python3 -B src/tabulate_results.py
pdftotext -raw paper/manuscript.pdf raw.txt
python3 -B src/verify_numbers.py raw.txt paper/manuscript.tex paper/manuscript.bbl
```

The [ledger](receipts/numbers.tsv) uses Poppler 26.12.0 raw reading order. An occurrence is a sequence of decimal digits optionally followed by a decimal point and digits. Signs and exponents can be separated by PDF extraction. The script compares signed tabular fields, scientific notation, numerical values, specified constants, structural numbers and bibliography entries, then checks the exact ledger for this edition. Alternative text extractors may join superscripts differently. The ledger counts occurrences, not independent observations. [Publication hashes](receipts/publication.sha256) bind the ledger to the PDF, submission, source, bibliography and extracted text.

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
