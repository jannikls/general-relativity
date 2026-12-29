# Signed changes including the angular tail

Use Python 3.10 or later and python-flint (tested with 0.9.0). Run the following in this directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
python3 -B upper.py
python3 -B tail_replay.py
python3 -B phase.py
```

* `upper.py` integrates the rational angular trial forms and certifies the strict Bernstein inequalities. Each row of `vectors.json` gives the azimuth, the two rational endpoints and the coefficient vectors of the trial polynomials in ascending powers of u. Multiply each polynomial by B to get the trial function.
* `tail.log` specifies 193 cells as m, first excluded angular index, two spin numerators with denominator 100000, inverse mesh spacing and separator numerator with denominator 10000. `tail_replay.py` checks coverage of the six strips and recomputes both form inequalities at 220 bits without a search. The 192-bit C++ generator and the Python implementation share FLINT.
* `phase.py` computes the two phase coordinates in (F2) at 256 bits on the outward enclosures in `../interval/release.log`. It reads the exact endpoint inventory and tests the integer levels, strict endpoint floors, gain on each branch and combined growing counts. `phase.log` gives the result. Optionally pass the name of a fresh 45-case transcript on the command line.
* `bash run.sh` regenerates the 193-cell partition with two serial C++ builds and compares them with each other and with the reference output. `build.log` records the result. This requires `shasum`, a C++20 compiler with ASan, UBSan and signed overflow trapping, and FLINT 3, MPFR and GMP development headers and libraries. Set `FLINT_PREFIX` to their common prefix if they are outside the default search paths and `CXX` to select a compiler other than clang++. The header is bundled in `../include/grproof/arb_core.hpp`. The two executable files and their output are temporary.

The manuscript gives the argument for the directions, changes at exact terminal contacts, variational bounds and checkpoint totals. Only changes of the raw index have spectral meaning. Endpoint differences include all real contacts in the intervening intervals, including any canceling pair. No assertion of exhaustive root isolation is made.
