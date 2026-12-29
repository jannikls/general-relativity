# Compensated angular rates and spectra

From this directory, run the standard-library consistency checks with Python 3.12.

~~~sh
python3 -B -I verify.py
~~~

The checks derive four CSV tables from the printed streams, compare the trial energies with the rounded energies, test reflection, compensation, signs and magnitudes, and check the axial control. For the 21 Hermitian pencils the script tests Gram positivity and brackets all 75 eigenvalues within 10⁻⁴⁹ of their printed values. It evaluates determinants with Gaussian integers and allows half a last place of uncertainty per real component of each printed matrix. Its error bound expands every permutation product in the entry errors. The test assumes the component roundings are correct. It also checks the recorded build hashes and extracts the generated connection from the symbolic transcript. It runs neither a field evolution nor a new interval or symbolic calculation.

The verifier also runs polar.py as a numerical cross-check of all 210 entries. It uses the same trial energies but obtains the profiles from a Taylor recurrence for the polar ODE. It computes the angular derivatives through order three and evaluates both Bianchi legs directly. A 72-node Gauss–Legendre rule integrates the source before integration by parts and the radial correction before conjugation. Each of the 630 complex values for the uncompensated, correction and completed terms must agree within an absolute tolerance of 10⁻⁹. This floating-point test supplies no interval enclosure.

## Full regeneration

On Linux with a C++20 compiler named g++, FLINT 3 with Arb, MPFR and GMP development headers and libraries, run the first two commands. The recorded builds used g++ 13 and FLINT 3.0.1 on x86-64. The third command needs SymPy. All three compare fresh output byte for byte with the supplied text. Formatting changes across SymPy versions may affect the transcript. The programs use temporary storage for executables and the header extracted from the common part of cert.cpp.

~~~sh
python3 -B replay.py angular
python3 -B replay.py sanitize
python3 -B replay.py symbolic
~~~

The angular stage compiles cert.cpp and split.cpp with optimization. The sanitize stage repeats with address and undefined-behavior sanitizers and signed-overflow traps. Both use arb_core.hpp. The checker counts inertia at two radii with both tail brackets and verifies a trial-vector residual including both omitted rows. It evaluates weighted moments with 1536-bit ball arithmetic, adds the analytic truncation allowances derived in the paper, isolates the finite spectra and tests the final decimal roundings. The justification for the allowances and for reducing the vacuum equations to these integrals is analytic.

The symbolic stage runs geometry.py for the tetrad, spin curvature, decoupling, projection and frame variation, then identity.py for the conjugation, differentiated correction, axial control and cut normal. The lines prefixed with `py ` in data/identities.txt reproduce connection.py, the first-order lift used by the pulse calculation.

## Guide to data

* **witness.txt** supplies 25 triples of nonnegative order, degree and trial energy. These are inputs to the bracket checks. Higher modes use a fresh search.
* **proof.txt** contains the main stream. Each W row gives order, degree, energy, weight discriminant and the square root of its absolute value. Each G row gives order, two degrees and the Gram entry in the physical norm for the transported profiles. Each B row gives basis, order, two degrees, then real and imaginary parts of the uncompensated term, correction and completed rate, followed by the completed modulus. Each L row gives metric tag, order, ascending index starting at zero and eigenvalue. The final real values are rounded to 54 decimal places. A printed zero alone establishes only the rounding.
* **extra.txt** concatenates the 17 further computations. Its W rows have the same format as above. Its A rows have the format of B rows. **split.txt** gives order, uncompensated term, eigenvalue and commutator contributions to the correction, and the ratio of total correction to uncompensated term for the spheroidal ground branch. **pair.txt** records the commands and matching hashes of the optimized and instrumented main streams.
* **catalog.csv**, **asymptotics.csv**, **modes.csv** and **eigenvalues.csv** collect the B, A, W and L rows respectively. Basis 0 uses unit spheroidal profiles S. Basis 1 uses z⁻³S with unit S. The input energies depend only on the absolute order. The opposite profile uses reflection with phase (−1) raised to the degree minus the least admissible degree. The reflected Hermitian matrix multiplies each completed column by that phase. Metric tag 0 uses basis 0 and the shear norm, tag 1 uses basis 1 and the norm of z³ times the shear profile, and tag 2 uses basis 1 and the shear norm.
