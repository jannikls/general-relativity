# Self-erasure in gravitational leptogenesis with nonlinear SU(2) gauge feedback and bounds on the radiation-era baryon yield

**Jannik Schilling · 31 December 2026**

This is the computational companion to the 32-page preprint. The integrated identity concerns a specified current with a fixed reference. Matching removes a shared endpoint. Removal of the remaining term needs a late decay estimate. A reset, independent incident charge, flux, a change of fields or storage outside the current can change the answer. No universal exclusion of gravitational leptogenesis is intended.

## Reading the evidence

| Paper | Evidence | Interpretation |
|---|---|---|
| Sections II–IV | `src/paper_checks.py`, `tests/exact.py`, `results/paper_checks.txt` | Transfer, initial conditions, polarization factors and independent units check |
| Sections V–VI, Table I | `src/bounds.cpp`, `results/*/bounds-*.txt`, `logs/constants.log` | Regular radiation on the fixed band. Gaps of 28.6911165, 42.4604373 and 42.2483236 decades respectively for unit mass in dX, unit effective variation and one nonnegative peak of height at most one. Finite response with bounded height gives 38.7162309 for the sourced part |
| Sections VII–X, Tables II–III | `src/helical.cpp`, `src/check_geometry.py`, `tests/exact.py`, `tests/constants.py` | Single-pitch nonlinear spacetimes with sudden or gradual conversion. The six distinct ceilings lie 37.6867 to 46.1409 decades below the benchmark |
| Section XI, Table IV | `src/modes.cpp`, `src/modes.inc` | Two linear wavenumbers with both helicities and columns. Photon bounds per logarithmic wavenumber are 1.119e-49 and 4.201e-49 |
| Section XII, Table V | `src/bounds.cpp`, `tests/constants.py` | Scalar charge violation. The Bessel recurrence and direct high orders use different interpolation meshes. The line at 11.69 was known from earlier exploratory work. Certification extends to the full continuum and both tails |
| Section XIII, Table VI | `results/mesh`, `logs/mesh.log`, `tests/check_mesh.py` | The 384-bit comparison uses all common physical samples and conversions, excluding mesh-dependent quantities |
| Formal statements | `lean/Erasure.lean`, `logs/lean.log` | Sixteen statements, their axiom dependencies and eight intentionally failing variants |
| Figure data | `figures/` | Plotting curves, markers and vector source generator. The proofs use the interval outputs |

The matched extensions of [Gorji, Kushwaha and Suyama](https://arxiv.org/abs/2601.13532v2) and [Maleknejad](https://arxiv.org/abs/2412.09490v1) are deductions in the accompanying preprint. The first authors explicitly set the initial charge to zero. The second calculation is a displacement with a finite right derivative. Their chosen initial data remain possible. Independently of matching, the first preprint's Eqs. (12)–(13) imply 1.18327814e7 in the units of its Eq. (14), which prints 10. The large value is a dimensional check outside perturbative validity. The [journal version](https://doi.org/10.1140/epjc/s10052-026-15991-8) of the second paper retains the ramp and lower endpoint.

## Read-only checks

Use the extracted archive root as working directory. Start with a Linux shell and Python 3.12. The first four Python checks require only the standard library. The corruption test uses a disposable copy. The archived results contain real intervals displayed as midpoint plus or minus radius. A zero midpoint may be implicit. The regular validator also verifies the source digests, output digests and the proof log. Leave assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B src/verify.py
python3 -B tests/check_mesh.py
python3 -B tests/conversions.py
python3 -B tests/check_text.py ../preprint/extracted.txt ../preprint/manuscript.tex ../preprint/manuscript.bbl
```

For the last command, place the paper and its sources together in a sibling directory named `preprint`. Extract the companion PDF with `pdftotext -raw manuscript.pdf extracted.txt` (Poppler 26.12.0) and supply the two named files from the companion source archive. The ledger in `results/numbers.tsv` covers every digit run, grouping a decimal with digits on both sides as one token. The check links displayed numerical results to enclosures, nearest or directed rounding, physical inputs and diagnostic logs. It checks all scientific expressions as complete mantissa–exponent pairs. Positive exponents can join the base in PDF extraction. Indices, analytic integers, equation labels, references, software versions and pagination have separate source or structural checks. The ledger preserves order and page and line positions. Different text extractors may change these. Token coverage does not constitute a formal proof of every displayed equation.

## New calculations

The numerical runs used C++17, FLINT with Arb and ACB, GMP, MPFR and POSIX threads. The programs use two C++ worker threads for opposite orientations or distinct wavenumbers. The launcher compiles and executes the three programs sequentially, with a 1200000 KiB per-process virtual memory limit on Linux. It compares with the named installation's output. Installation names are neutral platform labels. The arm64 build used Apple Clang and FLINT 3.6.0. Both x86-64 builds used GCC and FLINT 3.0.1. Byte identity is measured against the corresponding reference for each of the 27 files. A different library build can change printed headers or ball widths. Do not equate precision in bits with accuracy of the evolved solution.

```sh
bash src/run_arb.sh x86a
bash tests/mesh.sh
bash tests/negative.sh
```

Use `x86b` or `arm64` in the first command for the other installations. The mesh command works in a temporary build tree. The negative tests require a GNU/Linux shell and python-flint. Seven numerical changes trigger internal diagnostics. Halving the final nonlinear coefficient passes the trajectory checks but fails a separate conversion calculation. The three coordinated output changes in `tests/conversions.py` must all fail specifically at conversion checks, independently of digest mismatches. These tests are regressions with a relative decimal tolerance of 1e-11. The continuum bounds rely on the analytic arguments and the underlying ball arithmetic.

For the symbolic and independent numerical programs use SymPy, python-flint, mpmath, NumPy and SciPy. The recorded environment includes Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. The independent dynamics are floating-point diagnostics. Intermediate peaks are sampled, not certified suprema. All archived production trajectories use validated steps.

```sh
python3 -B src/check_geometry.py
python3 -B src/paper_checks.py
python3 -B tests/exact.py
python3 -B tests/constants.py
python3 -B tests/evolve.py
python3 -B src/compare.py
```

For the formal calculation set `LEAN_BIN` to a Lean 4.37.1 executable and provide `LEAN_PATH` for prebuilt compatible Mathlib and dependencies. The recorded Lean commit is `6be762c4573d467cf3159beda61a8e74cc269a36`. Use `bash lean/run.sh` from the archive root on Linux. The errors in the log after the clean base compilation are expected. The formal file assumes the differential law and the indicated energy and falloff hypotheses. The geometric derivation, bootstrap, continuum estimates and plasma assumptions are explained in the paper.

## Figures and preprint

To draw the figures using the supplied data, change into `figures`, run `python3 draw.py` and use pdfLaTeX on each of `kernel.tex`, `evolution.tex` and `washout.tex`. To regenerate the data first run `python3 -B figures/samples.py` from the archive root in a working copy. Dense curves use a separate solver. Markers use midpoint values. The absolute-value plot has a display floor at 1e-18.

The preprint source archive contains the vector PDFs, bibliography, bibliography style, formatted references and manuscript. Use pdfLaTeX, BibTeX and three more pdfLaTeX passes on the job `manuscript`. Exact reproduction used pdfTeX 1.40.24, TeX Live 2022, REVTeX 4.2e, Palatino metrics and outlines, mathpazo, FPL and Latin Modern fonts. A minimal TeX distribution may require the palatino, mathpazo and fpl font packages. The document omits generated dates and trailer IDs. The two independent unpacked builds matched the release PDF, including one that regenerated the bibliography from scratch.

## Data provenance

The production numerical files and formal source are preserved byte for byte. The public drivers use relative paths, neutral platform labels and checks of the accompanying evidence. System paths and build host names were removed from the transcripts. The independent calculation and altered-mesh files are included so that the comparison need not rely on a recorded pass message. The interval library, compiler, runtime and mathematical modeling assumptions are trusted.

`results/paper-digests.txt` identifies the external reading copies, which are excluded from this distribution. `logs/priority.tsv` is a historical citation metadata snapshot. The optional `src/priority.py` re-queries public metadata over the network. Neither metadata coverage nor the citation list establishes historical priority. All scientific checks described above operate without that query.

