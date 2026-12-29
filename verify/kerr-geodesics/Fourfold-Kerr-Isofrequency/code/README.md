# Fourfold Kerr isofrequency | numerical supplement

This directory runs independently of the paper and the source studies. All data paths are local. It contains the reference results as well as programs that recompute them from seeds, the target and the published benchmark. Units are G = c = M = 1. The azimuth is unwrapped and signed.

## Run

Use a writable copy on a POSIX system with Python 3.12, a C++17 compiler and GMP development headers and libraries including gmpxx. On Debian/Ubuntu the development package is libgmp-dev. On macOS the build recognizes the usual Apple Silicon Homebrew location. For other installations set GMP_PREFIX to the directory containing include/ and lib/. Set CXX to select the compiler executable.

Check the reference snapshot **before** running the programs. Use either `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. These hashes cover the distributed files. The progress log contains compiler and library versions and parallel completion order, so its bytes can change on replay.

From this directory, in a Python environment with the packages installed, run

```sh
sh run_verify.sh
```

To create the Python environment first, use

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
```

The pinned packages match the reference run. python-flint must be importable for the ball proofs. A preinstalled package on PYTHONPATH works too. No package is downloaded by the driver. The reference run used python-flint 0.9.0 with FLINT 3.6.0.

The driver builds two local executables, enables assertions and overwrites the result CSV files, numbers.tex and verification.log. Watch progress with `tail -f verification.log`. Success requires exit status zero and the final line **Verification complete**. The C++ integrations use up to four workers. No compiled binaries are distributed. A shorter proof-only replay on the supplied centers is

```sh
python3 -B certify.py
python3 -B recertify.py
python3 -B cusp.py
python3 -B higher.py
```

## Evidence and program map

| Modules | What to inspect |
|---|---|
| kerr_3freq.py, precise.py, hunt_triple.py | Forward map, numerical differentiation and refinement in a logarithmic separatrix offset. SPIN and TARGET are decimal strings. The first three fields of orbits.csv are exact box centers. Subsequent fields are working approximations. |
| certify.py | Nested forward derivatives, ball inversion, physical domain and four uniform contractions in certificate.csv. The field q_bound is the bound on the contraction factor. inverse_inf_bound bounds the maximum absolute row sum of the inverse. correction_bound bounds the center correction. |
| recertify.py | Second proof in the log using Carlson integrals, negative radial characteristic, univariate series and a fixed dyadic inverse approximation. Both proofs use FLINT. |
| sensitivity.py | Exact rational polynomial root isolation for decimal, partially rounded and fully rounded inputs. The root counts are 4, 2 and 4. In sensitivity.csv the gap columns refer to the fully rounded case. The semilatus rectum offset and midpoint potential are high-precision numerical estimates for the original orbit. |
| conventions.py | Symbolic derivative identities, FLINT third-kind convention, Carlson and quadrature tests. |
| cusp.py, higher.py | Contractions and Morin recognition in cusp.csv and swallowtail.csv. The displayed decimal enclosures are rounded outward. Execute the programs to reconstruct the smaller proof boxes. |
| trace.py | Fixed radial and polar frequency continuation in trace.csv. The contour and its interpolation are numerical. |
| scan.py, folds.py | Numerical screen in survey.csv and candidates.csv. Scalar interval Newton proofs and nonzero kernel derivatives in folds.csv. detUpex is the Mino determinant in the orbital chart. |
| validate.py, geodesic.cpp | Pericenter-start metric integrations in integration.csv. wbs.txt transcribes p, e, angle, radial and polar frequencies from [Warburton, Barack and Sago, Table II](https://arxiv.org/pdf/1301.3918#page=9). The common azimuthal frequency is 0.14 at spin 0.7. Comparisons are in wbs.csv. |
| verify_4orbits.py, bl.cpp | Separate reconstruction from the radial roots, exact brackets, Carlson evaluation and apocenter-start integration in opposite.csv. |
| checks.py, report.py | Additional differential, limiting-case, count and error tests. Validate the displayed rounding against whole balls, check binary64 rounding cells, and regenerate the manuscript definitions in numbers.tex. |

In CSV files, p, e and x are semilatus rectum, eccentricity and signed sine of the northern turning angle. E, L and Q denote specific energy, axial angular momentum and Carter constant. ra, rp, r3 and r4 denote A, B, C and D. O and U prefix the coordinate-time and Mino-time components in radial, polar, azimuthal order. Gamma is the mean of dt/dlambda. Jpex and J3 denote determinants in the element and constants charts. Read ball fields with flint.arb at high precision. Do not pass the decimal centers through float.

## Vector figures

The optional plotting step needs Matplotlib (tested with 3.10.3). Run `python3 -B figures.py` here after verification to regenerate crossings.pdf and elements.pdf. The coordinates come from trace.csv and orbits.csv. The conversion to plotting precision happens after the computations.

The checks establish a local lower bound and separate singularities. The grid is finite. Numerical integration errors have no rigorous truncation bounds. AI assisted in developing and checking the calculations. The proofs rely on the implemented mathematics and the arithmetic libraries.
