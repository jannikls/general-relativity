# Kerr resonance multiplicity · verification archive

The proof programs need Python 3.12, the packages pinned in `requirements.txt`, and a C++17 compiler. All geodesic inputs are local. No network, other project checkout, prior logs or saved orbit solver outputs are needed for the proof once dependencies are installed. Plotting is optional.

## Reproduce

From the unpacked `code/` directory, verify the release files **before** regenerating the logs.

```sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B run_all.py
```

On Linux the checksum command may be replaced by `sha256sum -c SHA256SUMS`. With the dependencies already installed, only the last line is needed. The default compiler is `clang++`. To select another compatible compiler, set `CXX` to its executable name. The driver creates all binaries and grid data in a temporary directory here, checks each exit status and writes the final success marker only after both global optimizations finish.

The recorded build used CPython 3.12.0, SymPy 1.14.0, mpmath 1.3.0, python-flint 0.9.0 and Apple Clang 17.0.0 on arm64. This working copy can use a local Apple Silicon python-flint installation under `.deps/` if the interpreter lacks it. That optional machine-specific cache is excluded from all portable releases and checksums. Individual Arb scripts use the packages of the active interpreter.

Do not use Python optimization. Every entry point rejects `-O`, and the driver tests this. The C++ flags are `-std=c++17 -O3 -fno-fast-math -ffp-contract=off`. The interval code requires IEEE 754 binary64, round-to-nearest, gradual underflow and correctly rounded elementary operations and square root. It rejects fast math and disabled assertions. Neither the interval nor the affine header is a general-purpose numerical library.

## What to inspect

| Files | Role |
|---|---|
| `four_points.py`, `endpoint.py`, `exact_signs.py` | Independent of third-party packages. Rational AGM probes, spherical limit and independent positive-series isolations. |
| `verify_proof.py`, `elementary.py`, `verify_sharp.py` | Exact period and Picard–Fuchs identities, Bernstein signs, persistence barrier and regular vector field. |
| `tables.py`, `interval.h`, `affine.h` | Arb grid, outward intervals and four-variable affine forms. |
| `outer.cpp`, `tail.cpp`, `fastcover.cpp` | Outer exclusion, reciprocal chart including the fold cutoff, and bounded chart. |
| `opt.cpp`, `certify_thresholds.py`, `algebraic.py` | Global optimization, contraction and uniqueness on both rectangles, exact elimination and irreducibility. |
| `certify_cusp.py`, `crosscheck.py` | Two 64-panel inclusions, gluing and an independent series check of the four point Jacobians. |
| `parameters.py` | Checks constants and guards against regression of both reviewed C++ branches. |
| `sturm.py` | Auxiliary exact counts on embedded example families. These counts play no role in the global proof. |
| `curve.py`, `figures.py` | Rational mesh enclosures and optional vector rendering. |
| `flux_check.py`, `tangency.csv` | Separate, nonrigorous flux diagnostic described below. |

The large-gap exclusion initializes the lower bound of `D/J` to zero and intersects only upper bounds. The cumulative outer counter includes the supplementary strip. The optimizer checks positive `z` before using the free-`b` discard for cusps. A depth-cap failure is an error. In the C++ files `H` denotes the radial scale K, `r` is the paper's shape ratio, and `L` in the derivative evaluation denotes the scaled polar logarithmic derivative. The continuation script uses the unscaled logarithmic slope.

## Logs and paper cross-check

- `logs/verification.log` records the software versions, rational inequalities, exact polynomials, enclosures and traversal counts. Panel bounds are outward integers in units of 10^-6. The 126-place spins are checked directly against Arb balls.
- `logs/curve.csv` gives exact rational Q and lower and upper integers for the ratio in units of 10^-12. `logs/paths.csv` lists the original panel vertices. The certificate checks coordinate errors below 2 times 10^-10 before rounding for display. The connected paths are certified over whole panels. Lines between plotting samples have no proof role.
- `logs/manuscript.log` records the numerical comparison with the paper. To repeat it, pass the path to the manuscript as an argument after running the suite. The audit checks the recorded build versions and counts as well as the numbers. Compiler changes may alter the recorded environment or subdivision counts. The audit does not parse proofs or verify bibliographic metadata.

In the complete package, from `code/`, run

```sh
python3 -B audit_manuscript.py ../manuscript.tex
python3 -m pip install matplotlib==3.10.3
python3 -B figures.py ../figures
```

In a standalone copy use the actual path to the TeX file for the optional audit. Running `python3 -B figures.py` without an argument writes both vector PDFs under `figures/` in the current directory. Plotting reads the generated logs and requires a successful run. A new platform can change font or PDF serialization.

## Flux data provenance

`tangency.csv` is the unmodified torus-averaged catalogue from the companion EMRI study (frequency-domain Teukolsky calculation with pybhpt 1.1.1). It contains specific, mass-scaled labels, derivatives and truncated mode sums. The I and H suffixes denote infinity and horizon loss channels. The particle rates are minus their sum in slow time. The driver recomputes the signed drift and slope difference for 52 fold or cusp samples and the drift for the three witness tori. It does not solve the perturbation equation, bound omitted modes, evolve inspirals or certify the flux data. No part of the mathematical proof depends on this catalogue.

All results rely on the analytic reductions in the paper and the arithmetic contract above. AI assisted the construction and review of the programs. This archive is a reproducible computer-assisted argument, without formal proof-assistant certification.
