# Calculation and replay

**Physical scope.** The construction treats the two ends as nearly extremal, identical and instantaneously spherical. The exterior field is a static flat dipole at each separation. The coupling runs at one loop, the state is antiperiodic, the Dirac barrier uses zero energy and the nine channel weights have the prescribed multiplicities. Paths in the ramp, including quark masses, are phenomenological. The input box does not cover changes of theory, thresholds, unknown UV physics, shifts of the orbital force, interactions, radiative losses into the throat or condensate rearrangement.

The exact gravitational statement is the radial Einstein identity under spherical symmetry. The leading perturbation uses a projected stress. The charge bound requires the isolated orbital test. The stationary spin result requires a passive undriven response. The two sets of boundary conditions cannot simultaneously describe an orbit. No theorem about general nonspherical stability, QFC equality, creation probability, a unique Schwinger lifetime or usable channel capacity is certified. The scan maxima for time, separation and integrated count have no global error bars.

## Verification levels

1. **Rational and integer arithmetic.** Python's standard-library fractions check the reduced field equations, coset subtractions and integrality. The finite state counts are exact integers before converting their logarithms to floating point. The numerical interval claims are separate.
2. **Arb.** Three anonymized logs retain 221 named enclosures at each of 256 and 512 bits. Sample 1 used arm64 and FLINT 3.6.0. Samples 2 and 3 used Linux x86-64 and FLINT 3.0.1. Their headers retain the source hash at execution. The public C++ program changes only the reference run label, normalized in the archived keys too. The verifier checks the public source digest and compares [fresh output](evidence/independent/control.log) to both Linux logs. The archived and fresh values agree exactly from the FLINT line through the end of the second run.
3. **Independent checks.** [The second interval solver](src/intervals.py) uses a different fixed point and quadrature. Its [first](evidence/independent/a.log) and [second](evidence/independent/b.log) Linux runs used python-flint 0.9.0 with FLINT 3.6.0. There are 196 explicit midpoint-radius fields per precision. A purely radial interval for the difference between two highly uncertain large roots has no printed midpoint and is outside that tally. Intersection is checked across all four streams. The [tensor calculation](src/geometry.py) uses SymPy 1.14.0 to check the radial equations and thermodynamics, and cross-checks the exact rows and integer counts. [Additional identities](src/identities.py) include a log-gamma calculation.
4. **Formal algebra.** Lean 4.37.1 and matching Mathlib checked the [first 18 statements](src/Upstream.lean) and [12 further statements](src/Extension.lean). The [compiler record](evidence/lean/lean.log) includes the three standard axioms and a rejection inside every changed proof. A second set of 30 changes was also rejected, with 32 proof diagnostics. The [second generator](src/negative.py) and the first diagnostic positions below allow offline validation of the proof spans. Recompiling requires Lean and Mathlib. Rejection means an unchanged proof fails on the edited statement. It need not make that statement false.
5. **Numerical exploration.** Python 3.12, NumPy 2.1.3 and SciPy 1.15.3 produced the [quadrature](evidence/continuum.txt), [scan](evidence/scan.txt) and [sensitivity experiment](evidence/breakers.txt). No proof relies on double-precision optimization.

## Optional calculations

The offline verification command requires only the standard library. The following independent replays require the dependencies above. Run them in the top-level directory, keeping new outputs outside the release. The C++ program requires the development headers and libraries for FLINT 3, MPFR and GMP. Its two workers use distinct precisions.

~~~sh
python3 -B src/intervals.py
python3 -B src/geometry.py
python3 -B src/identities.py
python3 -B src/continuum.py
python3 -B src/scan.py
python3 -B src/breakers.py
work=$(mktemp -d)
c++ -std=c++17 -O2 -pthread src/cert.cpp -lflint -lmpfr -lgmp -o "$work/run"
"$work/run"
~~~

With Lean 4.37.1 and a matching built Mathlib on LEAN_PATH, use the same scratch directory for the two sets of proof diagnostics. The second negative compilation must fail within all 30 theorem spans.

~~~sh
cp src/*.lean src/mutate.py src/negative.py "$work/"
(
  cd "$work" || exit 1
  python3 -B mutate.py
  python3 -B negative.py > Fresh.lean
  lean -DwarningAsError=true Both.lean
  lean Fresh.lean
)
~~~

The second negative file has SHA-256 `40ba8bb02250a7ce14b144264f3d5c41c5f91f177099c729a718a08197c62e1e`. The first diagnostic lines in theorem order were 11, 14, 19, 25, 34, 39, 45, 49, 56, 63, 66, 81, 86, 91, 93, 111, 135, 144, 171, 180, 184, 188, 194, 199, 205, 213, 218, 221, 227 and 231. The full log supplied is for the first set. The optional bibliographic scripts use requests and network access. The PDF search also uses pdftotext.

## Trust boundary

The manifest covers all regular files except itself. The verifier pins all manifest rows except its own. Compare the release to a digest obtained independently before executing code. Local hashes alone cannot establish provenance. Mutation tests check accidental edits, links, omitted files, rehashed substitutions and optimized invocations. These checks do not formalize the numerical software, calculus, physical hypotheses or dynamics.
