# Vacuum AdS4 resonances and standing geons
Jannik Schilling

Run `python3 -Bu verify.py` from this extracted directory. The computation is
offline. It requires a Unix system with fork, Python 3.12 with the packages
in requirements.txt, Clang with C++20 and the address and undefined behavior
sanitizer runtimes, FLINT 3, MPFR and GMP with development headers. On Apple
Silicon the default prefix is /opt/homebrew. Elsewhere use FLINT_PREFIX and
CXX to override the prefix and compiler. WORKERS sets the process count for
the larger polynomial solves. Python optimization is refused.

The driver stages only program files into a new temporary tree. It regenerates
the expected data before comparing bytes, builds both C++ programs in two
configurations, then runs the cross-checks against regenerated data. No network,
sibling checkout or local project library is required. The two grproof headers
and the Python curvature helper are included. Run the driver instead of invoking
individual producers in the reference directories. Individual producers write
their outputs in the current directory.

* cubic/tensor.tsv contains row kind, output, three signed labels, kinetic
  weight and coefficient. T denotes a monomial, D an ordinary derivative, B
  the derivative in the complex conjugate variable and U the upward test.
  Labels give polarization, degree, overtone and azimuthal number. The separate
  onset calculation describes balanced Taylor coefficients. The interval
  evolution uses only the six named modes.
* standing/metric.dat contains the physical coefficients of orders one to four.
  standing/fifth.dat contains the polynomial part of order five. Add the
  primitive times the **unmodified** Regge–Wheeler mode at the fundamental
  as in standing/fifth.py, equations in the paper and conformal/check_fifth.py.
  Without that term the fifth field is incomplete. Headers read
  n k r i j a b d count. Each of the next count lines gives the powers of
  cos(x), cos(theta), x/sin(x), pi squared and a rational multiplier.
  Apply the prefactor sin(x)^a cos(x)^b (1-u^2)^(d/2).
  The column multipliers are 1, X, iY. Negative harmonics reverse the sign for
  each time index and once more for column 2. Include k=0 only once.
  tests.dat instead starts with k, degree and sector (0 or 1).
* conformal/ regenerates the two standing shapes in a different amplitude
  convention. A and B label the two real shapes, D the out-of-phase test.
  fourth.json is radial forcing for the independent order-four quadratures.
  charges.py uses action symmetry. mixed.py recomputes six mixed entries.
  probe_check.py tests the projected equations and check_fifth.py independently
  substitutes the supplied quintic representative into the conformal equations.
  This last check is a residual check, not an independent search for that field.

All results concern finite perturbation theory and the indicated polynomial
ODE. There is no assumption of a general periodic inverse.
