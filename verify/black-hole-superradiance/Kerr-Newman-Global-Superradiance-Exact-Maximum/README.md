# The Kerr–Newman maximum

Jannik Schilling

Extract into an empty directory on a 64-bit Unix system. Run

    python3 -B verify.py

The driver regenerates the numerical inequalities, including both analytic calculations. It checks every distributed file against SHA256SUMS before and after the calculation. Python optimization is refused. No network, private tree, downloaded proof data, precompiled object or external project header is needed.

Use CPython 3.12 with python-flint 0.9.0 and SymPy 1.14, a C++20 compiler, FLINT 3 with Arb, MPFR and GMP development headers and libraries. On macOS use Apple Clang and Homebrew. On Ubuntu 24.04 install g++, libflint-dev, libmpfr-dev, libgmp-dev. CXX can select a compiler and FLINT_PREFIX a common installed prefix. Use round-to-nearest IEEE binary64 with gradual underflow and correctly rounded basic operations and square root. Keep the driver's flags. Standard output includes the measured bounds. A failure at any step invalidates that replay.

The default is serial. KN_JOBS controls independent processes on a compute server, up to 16. The C++ dispatch is reduced to one arithmetic worker per process. A selected run such as

    python3 -B verify.py --stage formulas --stage tables

checks only those stages. The union of the following stages is the full verification.

* formulas checks separation, currents, comparison and derivative identities.
* global, sectors, flux check all-mode caps, angular bins, the flux barrier and the 91 small-s tests.
* first and refine compile instrumented copies in temporary storage, re-evaluate both radial searches, match the path logs and compare all endpoint bits with radial/open_leaves.csv. The first stage also uses the refinement records checked by refine.
* tables checks the two transfers, the independent charge equation, exact dyadics, the trial location and radial counts. It requires the replayed records from the other stages for the theorem.
* branch re-evaluates the final radial matching, all analytic patches and tensor samples, the Kerr face, a fixed-charge spin–mass Hessian and the stationary bracket. It also checks the empty point projections and the moving disk inputs. The short label “hessian” in peak/certificate.log means only the two spin and mass coordinates. The “unshifted corner” is the corner of the unshifted Kerr rectangle discussed in “Two different charge derivatives”.
* disks, nodes, surface and curvature perform separate 256-bit ball calculations with a different infinite tail, matrix interpolation, closed cells and finite differences. Their stronger signs and margins appear in the paper. The optional interval inertia survey printed by surface is inconclusive on some cells. The direct directional test in curvature proves indefiniteness at one interior point.
* spin checks the separate fixed-spin example at 99/100.

The reference outputs constrain the calculation but do not replace it. The proposal tables peak/nodes.txt, peak/max1.seed and spin/trial are checked as approximations. The shared headers are in libgrproof/include. The drivers in checks insert endpoint diagnostics without changing the tested inequalities. Keep all files with Unix newlines.
