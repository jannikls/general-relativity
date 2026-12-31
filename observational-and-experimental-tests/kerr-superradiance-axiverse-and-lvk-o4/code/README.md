# Kerr scalar growth intervals and O4 merger spins

Jannik Schilling · 31 December 2026

This is the numerical companion to *Certified four-dimensional Kerr scalar superradiance subintervals for electromagnetic black-hole spins and exploratory O4a/O4b gravitational-wave population tests*.

## Reading the results

The search tested 16 scenarios for 11 electromagnetic objects. **13 scenarios for nine objects** gave a total of 42 continuous fast subintervals. Each sector has ℓ = m. The radial label follows numerical continuation. [Certified energies and floors](results/certified_intervals.csv) give the intervals on which the strict Kerr growth test holds at fixed physical inputs. The 242 pieces consist of 101 each for M33 X-7 and Ark 564 in 322 and one each for the other 40 rows. [Numerical windows](results/bands.csv) have paired [edge tests](results/edge_tests.csv) and partial interior coverage. They have no uniform proof over their full widths. The matched M87* comparison in [leading rates](results/leading_211.csv) holds the spin, budget, clock and two masses fixed. It cannot correct published posteriors.

The O4a permutation tail is 0.211689. With predictors held fixed, the O4b log density difference is −4.83765 nats. The [event decomposition](data/holdout.csv) includes GW241011_233834 at −4.56860 nats. [Statistical results](results/gw.json) include unfavorable tests and sensitivity runs. A summary statistic with no population integration or detection normalization cannot resolve the disagreement between [Ning et al.](https://arxiv.org/abs/2607.01317) and [Kou et al.](https://arxiv.org/abs/2609.02678).

Start with the [results and assumptions](RESULTS.md), [analytic argument](PROOF.md) and [provenance](DATA_PROVENANCE.md). The linear timing results condition on spin, duration, cloud evolution and accretion assumptions. No string compactification or entire axiverse is excluded.

## Offline verification

Use an unpacked copy on a writable filesystem, 64-bit Python 3.12 and the packages in requirements.txt. Commands run from the root of this directory. The environment can be outside the package. Network access is needed for dependency installation unless the wheels are available locally.

```sh
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B code/verify.py
JOBS=4 python3 -B code/verify.py --full
```

The first command after installation checks the hashes, reduces the certificates from three anonymized runs, tests exact joins and the fixed holdout, rebuilds tables, repeats the simulations and runs live spectral probes. The full command also evaluates every point and piece at both precisions. JOBS controls point workers. Piece replay uses four workers. Assertions are essential, and optimized execution is rejected. On arm64, SciPy 1.17.1 with Python 3.12 and NumPy 2.1.3 passed when the pinned SciPy 1.15.3 wheel did not load.

The finite, positive scan masses in CSV and JSON may differ by at most one unit in the last binary place across platforms. The certified CSV values must agree exactly. Numeric scores can change slightly with the optimizer. The reference fit, error quartile order and random generator state are retained. The independent profile fit can differ in the last decimal places.

## Reproducing individual checks

- [Proof kernel](code/cert.py) and [uniform check](code/strip.py) implement the infinite-tail, pole, zero-count and interval tests. The three recorded runs A, B and C preserve original precision, architecture and resource metadata. They are separate from the two later four-worker replays. The [replay excerpts](logs/replays.txt) report 464 point and 484 piece evaluations per replay, counting both precisions.
- Run `bash lean/run.sh /absolute/path/to/build` for Lean 4.37.1 with the matching compiled Mathlib already in the build's Lake packages. The script checks the six declarations and six mutations. [Axiom and rejection summary](logs/lean.txt) records the unmodified declarations and the outcome of each negative test. Only elementary inequalities are formalized.
- Run `bash checks/native.sh` with C++17, FLINT 3 development headers, GMP, MPFR and the compiler sanitizer runtimes. This builds the driver and locator with optimization and then ASan/UBSan, replays the Python kernels with sanitizer runtimes loaded, and checks their output with the instrumented driver. Prebuilt wheels and libraries are not instrumented. Leak checking is off. The native driver tests timing on every record and the horizon condition on fast points. Uniform horizon bounds are evaluated in the Python kernel.
- Run `python3 -B checks/coverage.py` for independent rational joins and budget checks. Run `python3 -B checks/spectrum.py` and `python3 -B checks/cold.py` for finite-depth comparisons by a different angular and radial implementation. These are numerical diagnostics. Their [results](logs/independent.txt) include the weak 211 crossing check.
- Run `python3 -B checks/holdout.py` to check the event contributions. Run `python3 -B checks/population.py` and `python3 -B checks/strata.py` to repeat the independent fit and stress tests. See [selected outputs](logs/population.txt). The 4.0 and 4.1 lists overlap. The original release projections retain missing values.
- Run `python3 -B checks/plates.py` to regenerate the six numerical table bodies and the three plot sources in plates/. Compile each of margins.tex, tiles.tex and prediction.tex twice with pdfLaTeX in that directory. The drawings use TikZ and Palatino. The manuscript source bundle already contains the resulting vector PDFs.
- [Paper fingerprints](sources/primary.csv), [release files](sources/releases.csv), [full event identifiers and digests](sources/events.csv) and [verification excerpts](logs/provenance.txt) pin the public inputs. The data guide gives the commands for comparison to the collaboration snapshot and remnant extraction. No article PDF, executable, dependency tree or compiled proof is distributed.

The optional locator in code/locate.sh is designed for Linux. It writes candidate files to a separate directory for inspection. Live proofs start from the supplied decimal candidates and require no regeneration of floating-point locators.

