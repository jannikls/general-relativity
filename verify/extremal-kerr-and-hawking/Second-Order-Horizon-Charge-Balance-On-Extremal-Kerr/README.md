# Second-order horizon-charge balance on extremal Kerr

Jannik Schilling

## Offline verification

Unzip into an empty directory and run the following command from that directory. CPython 3.12 was used. This step uses only the standard library, makes no network calls, creates no bytecode, and needs no adjacent project or compiled library.

~~~sh
python3 -B verify.py
~~~

The verifier checks its entire inventory before and after the tests. It checks hashes for the actual inputs and results of the recorded remote jobs, regenerates the signed diagonal table in memory, checks the mode identities and reflection, re-extracts the frame module from the symbolic transcript, and reduces nine traces. It tests refusal under both Python optimization modes for every command-line script. The generated connection.py is a library with no command-line interface. The offline checks do not compile C++ or solve the wave equation.

## Exact and numerical evidence

* aretakis_r2_raw.py derives the background geometry, spin operators, source, optical identities, compensator and integration by parts using SymPy. Lines prefixed by "py " in symbolic.log produce connection.py. identities.py checks further algebra, the angular action by smooth quadrature and the conditional powers using the generated lift. These calculations check the reductions in the proofs. They do not constitute a formal proof of the analytic hypotheses.
* aretakis_r2_cert.cpp with the supplied include/grproof/arb_core.hpp uses FLINT/Arb. The search build locates trial energies. A separate checker reads ordered triples (nonnegative order, degree, trial energy) from witness.txt, brackets both inertias for both radii, and checks residuals and rounding. Each trial is a witness, not a certified 80-place claim. The proof uses the tail penalty even if dropping it happens to give the same digits. Source inspection and input digests matter.
* cert.txt contains W (degree, signed order, spin, separation value, discriminant, two weight components, offset, angular and radial magnitudes, two normalized product components), B (order, two degrees, real part, imaginary part, modulus), D (degree, order, real diagonal and modulus relative to the axisymmetric control). The final real fields have 50 decimal places. catalog.csv is the derived diagonal table. subset.txt is the original lower-degree comparison. independent.py recomputes 1175 real outputs by the polar equation and unreduced integral. This is a numerical cross-check of the interval calculation.
* evolution.py reconstructs the linear wave, computes the source and evolves the forced zero mode. The suffixes 0, 1, 2 in traces/ mean coarse, middle, fine. The hostA series is the paper's reference, hostB is the other original series and grid is the separate repeat. The recorded new runs reproduce the grid files exactly. This is not a prediction of byte equality on future platforms.
* Each row records level, resolutions, time, first-order norms, curvature scales and errors, and a Bianchi residual. C and direct are the two frame terms. S is the projected source, I its integral, H the raw field extraction. Use H(v) − H(0) + C(v) − C(0). F2 and Fr2 are norms. Focus is integrated angular mean focusing. The area diagnostic uses zero terminal expansion. Sampling is every second time step. diagnostics.py contains the reductions.

## Optional new computation

Only the author’s personal Modal workspace jannik-21093 is allowed by the launcher. New runs consume remote compute. With the personal CLI profile already configured and the Modal SDK installed (tested with 1.5.3), use

~~~sh
MODAL_PROFILE=personal python3 -Bu replay.py
~~~

Named jobs can follow the script name. The default runs release, sanitize, mutations, independent, grid0, grid1 and grid2. Both native builds start without witnesses, certificates, traces or generated connection. The sanitized native build uses ASan and UBSan. Python and the system libraries are stock binaries. The independent job needs the published values for comparison. Each evolution receives only the evolution and connection modules and the worker. The recorded replay.log identifies tool versions, inputs, outputs and the four deliberate rejections. Fresh logs go to stdout. Keep new logs outside this directory.

The image uses Ubuntu 24.04, Python 3.12, g++ in C++20 mode, FLINT 3.0.1, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1 in the recorded run. Unpinned image dependencies may change. The two original runs must agree to 0.01% for the specified diagnostics. The separate repeat differs by 0.02388116% on the finest corrected endpoint. The launcher compares new corrected endpoints against a 0.0239% relative threshold based on that observation. No tolerance is a continuum error bound. The floating-point experiment is separate from the interval certificate and does not solve the nonlinear metric constraints.
