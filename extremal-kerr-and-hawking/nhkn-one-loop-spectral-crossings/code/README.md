# Spectral crossings and local heat kernel of extremal Kerr–Newman

Jannik Schilling

This companion contains the proof calculations and the data for the paper. It runs locally and makes no service calls. The physics input is the separated radiative Einstein–Maxwell system specified in the paper. The replay verifies numerical and symbolic parts of the proofs. It does not construct an exterior Euclidean determinant.

## Replay

The tested environment has Python 3.12, python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.1.3. Install the Python dependencies with `python3 -m pip install -r requirements.txt` if needed. The native regeneration also requires a C++20 compiler with the address and undefined behavior sanitizers, a POSIX shell and development headers and libraries for FLINT 3 (with Arb), MPFR and GMP. On macOS the default is Homebrew and Apple Clang. Set FLINT_PREFIX to override the prefix. On Linux the script uses g++ and system include and library locations. CXX can override the compiler.

Run from the extracted directory with Python assertions enabled.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
python3 -Bu verify_all.py --replay
```

The driver checks the included SHA256SUMS, recalculates both spectral counts and both symbolic reductions, builds optimized and sanitized executables under `.build`, and compares each complete stream with certificate.txt. Each build runs 32 ordered single-shard calls in series. The no-argument executable also runs serially. Only the driver with --replay needs the C++ toolchain. Without that flag all Python checks still run. REJECT lines are expected negative controls. Success ends with PASS offline verification. A failed test raises an exception or exits nonzero.

## Data

* `crossings.tsv` contains the exact consecutive integers bracketing the rotation parameter t in units of 10^-74, then the spin fraction s, charge fraction q and angle chi in radians rounded to 68 places. The indices are absolute azimuth, zero-based rank and four times the threshold radicand. The first three rows are the global events in the paper. Other rows are local enclosures. Regenerate with `python3 -B dirac.py`.
* `short.tsv` gives the 16-place spin and charge table. The program `values.py` tests both sets of decimal rounding walls using rational inequalities on the squares. It also checks the abbreviated spin prefixes, comparisons with earlier numbers and rational constants used in the proofs.
* `certificate.txt` has 129 arc rows, 100 crossing rows and 192 ground samples. Each pair [a,b]e-44 represents the closed interval with endpoints a and b multiplied by 10^-44. Its width is at most two such units. The row order follows the native shards.
* For arc index i, chi is i times pi/256. Fields are s, q, local area coefficient, projected area coefficient, scaled inverse coupling and equality temperatures, tensor log coefficient, interspin coupling, equatorial and polar scaled profiles, dimensionless tensor slope and the equatorial charge-weighted photon coefficient. Both temperatures are multiplied by M cubed over Newton's constant. The Kerr row gives scaled limits only.
* A cut row starts with the same three indices as crossings.tsv. Its intervals are t, s, q and chi. A sample row starts with i and absolute azimuth, at t = i/128. Its intervals are the ground radicand, effective mass squared, real weight and imaginary weight.
* `symbolic.txt` is the exact expected standard output of `nhkn_1loop_raw.py`. The latter computes coframe curvature, gauge transformations, the canonical two-form bundle traces, the spherical reduction, the uniform estimates and the projected tensor lift. The independent checks use coordinates in `geometry.py`, an unrestricted polynomial ring in `bundle.py`, and rational Taylor coefficients of the full parent in `thermal.py`.

## Methods and point queries

The native squared band matrix in `nhkn_1loop_cert.cpp` uses the included header `include/grproof/arb_core.hpp`. The wrapper handles ownership, arithmetic and decimal endpoints around FLINT/Arb. The Python square in `spectrum.py` uses longer projections. The unsquared method in `dirac.py` constructs Jacobi entries and computes a finite spectral flow between walls, testing both tail corrections. The independent row verifier `certificate.py` also uses a pole series for the mixed axial mode and a decoupled scalar check at Kerr. All counts ultimately use Arb. No floating-point eigensolver tolerance determines a proof decision.

```sh
python3 -B evaluate.py 1/2 0
python3 -B spectrum.py 1/2 --m 2 --rank 0
python3 -B spectrum.py 1/4
python3 -B spectrum.py 1/3
```

The first argument is the exact fraction 2 chi / pi, where s = sin(chi). The second positional argument of evaluate.py is the polar cosine. Omitting --m asks for the global infimum. This can be expensive just below the accumulation boundary. Unresolved tail signs or insufficient precision stop the evaluator.

## Figures

The PDF plots and their label record are included. With pdfLaTeX, mathpazo, Palatino, geometry, graphicx and xcolor, use `python3 -B make_figures.py --check` to compare a fresh build byte for byte. Run without --check in a disposable copy to regenerate with a different TeX distribution. Font and engine versions can affect the PDF bytes. Plot coordinates use floating-point display values from the verified intervals. The plots are separate from sign and rounding tests.
