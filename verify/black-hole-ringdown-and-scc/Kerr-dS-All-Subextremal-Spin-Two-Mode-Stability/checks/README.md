# Algebra, frequency comparisons and interval checks

The analytic proof in the paper supplies the global arguments. These programs test individual equations and inequalities. The proof assistant sources and their own build instructions are in the sibling directory `lean`.

## Running the checks

Use Python 3.12 with assertions enabled. From this directory, the following commands install the pinned packages in an isolated environment and start the default checks.

```sh
python3 -m venv /tmp/kds-verify
/tmp/kds-verify/bin/python -m pip install -r requirements.txt
/tmp/kds-verify/bin/python -B verify_all.py
```

The numerical tests and exact verification run offline after installation. The full command for the transcript in `replay.log` is

```sh
python3 -B verify_all.py --cover --native --lean-tables
```

Options can be combined.

- `--cover` checks the compactified variable changes symbolically and regenerates the subdivisions with python-flint at 128 and 192 bits.
- `--native` compiles both independent C++ tests in a temporary directory, using a C++20 compiler and development headers for FLINT 3, MPFR and GMP. Standard system and Homebrew locations are supported. Set CXX, CPPFLAGS and LDFLAGS for a custom installation. The tests also check that two deliberately widened domains fail.
- `--lean-tables` reads the three polynomial and octree files in the accompanying Lean source. This step requires no Lean installation. It compares all 2,628 nonzero coefficients and their positions, verifies 377 grid identities for five bivariate tables at their full bidegrees, and compares every subdivision and label. Run the separate Lean replay to check the proofs.

## Algebra and conventions

The root unit is the event horizon radius. The root polynomial, time coordinate and angular parameter follow the paper. In `modes/event.py`, z, Z and t denote y, the seam o and the outer coordinate Z of the paper. The variable A denotes the nonnegative numerator of the inverse-coordinate term in the potential. The six columns of `modes/multiplier.csv` are the exponents of y − 1, o − y, Z − o, that numerator and the excess in the seam inequality, followed by the coefficient. There is no header. All omitted coefficients are zero.

`modes/event.py` expands the cleared Riccati remainder over the integers. `modes/reexpand.py` differentiates before introducing the cone variables and then compares the full result with the CSV. `modes/alternative.py` computes the five geometry tables by binomial convolution. `modes/tetrad.py` derives the separated potentials and curvature terms. The pullbacks, row products, currents, angular tests and limiting special-function substitutions are in the other mode scripts. `modes/resonance.py` keeps the exceptional coefficient free to check both the first and the second row examples.

`kernel/check.py` runs the principal tensor, gauge sign, normal form, Carter and chart calculations. `kernel/dual_number_kernel_check.py` computes the connection, closed conformal Killing–Yano residuals and Ricci rows over exact multivariate rational functions with a single square-zero parameter. It restores the infinitesimal acceleration before the full curvature check. It assumes an orthogonally transitive ordinary chart with independent eigenvalues and adapted Killing generators. In these files h is Λ/3, as distinct from the root notation of the mode equations.

`kernel/stationary_check.py` uses an independent ring with a four-dimensional square-zero ideal to check six rational examples, including a/M = 21/20. Its two determinant identities are symbolic. `kernel/static_jets.py` checks the two dipole reductions. `kernel/bounds_check.py` tests auxiliary small-frequency bounds by exact rational arithmetic. The extra stress test in `cover/stress.cpp` checks scaled axis and corner determinants and several Starobinsky estimates on interval boxes. None of these calculations establishes global coordinate existence, gauge gluing, a spectral theorem or nonlinear stability.

## Reproducing the numerical comparisons

Run `python3 -B anchors.py`. The original radial equation is cleared by multiplying by the radial quartic. In the exchanged variable t the extra denominator is (1 + δt)², and the matching determinant uses t(1 − t) times the derivative. Each endpoint series has leading coefficient one. K in this program denotes L − 3(1 − α). Roots in the fixed-K test are obtained independently with slightly different starting values for each equation. For all three searches the branch, root diameter and comparison to a nearby nonzero value must pass. The physical rotating tests solve for frequency and angular parameter together, then check the exchanged residual. The digits and distances are finite-precision regressions without certified root enclosures.

- The static gravitational comparison uses the continued-fraction value in [Konoplya and Zhidenko, Sec. 3](https://arxiv.org/pdf/hep-th/0402080#page=5), [JHEP 06 (2004) 037](https://doi.org/10.1088/1126-6708/2004/06/037). Use the quadrupole fundamental at ΛM² = 0.02 and compare Mω with 0.33839143 − 0.08175645 i.
- The small-spin comparison uses the coefficient of m(a/M) in [Tattersall, Eq. (18) and Table I](https://arxiv.org/pdf/1808.10758#page=8), [Phys. Rev. D 98 (2018) 104013](https://doi.org/10.1103/PhysRevD.98.104013). It is the continued-fraction column quoting [Yoshida, Uchikata and Futamase](https://doi.org/10.1103/PhysRevD.81.044005). Set Λ = 3, M = 0.1205, a = 0.0001 and take the difference between m = 2 and m = −2, multiplied by M/(4a). Compare this finite splitting with 0.67564 + 0.0092 i. The two higher rotations are additional internal regression values.

## Interval certificate

`cover/forest.json` stores the 24 root octants as ordered subtrees with summary counts and digests. The field tree is base64 of the zlib-compressed preorder traversal. Tag 0 starts an internal node with eight children. Tags 1 and 2 mark a direct or bent leaf. The low bit of each child number selects the half of the first free coordinate, then the next two bits select the halves of the other two. `cover/replay.py` decodes the topology, verifies the total dyadic volume of every subtree, and sends ordered leaf addresses to `cover/check.cpp` when requested. A bend label means that the direct interval test was inconclusive. The physical potential can still be positive on that cell. See [the calculation](cover/README.md) for formulas.
