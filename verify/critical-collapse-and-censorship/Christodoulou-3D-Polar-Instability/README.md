# Polar curvature modes on Christodoulou interiors

Supplement to the manuscript by Jannik Schilling. Run from a fresh extraction.
All project inputs are local. Third-party libraries and the compiler are external.

## Reproduce the reference computation

Tested with Python 3.12.0 on Apple silicon, clang++ with C++20 and Homebrew
FLINT 3.6.0, GMP and MPFR under /opt/homebrew. Install matching development
headers and libraries first. The reader checks the native FLINT version.
Use a fresh Python environment with assertions enabled.

    python3 -m venv ../polar-env
    . ../polar-env/bin/activate
    python3 -m pip install sympy==1.14.0 mpmath==1.3.0 python-flint==0.9.0
    shasum -a 256 -c SHA256SUMS
    python3 -B verify_all.py
    shasum -a 256 -c SHA256SUMS

The first check authenticates files against the included manifest. The second
tests byte agreement after regeneration. The reference transcript is retained.
Other compilers, library builds and platforms can change rounding or diagnostic
bytes. For other installation prefixes adjust the include, library and runtime
search paths in verify_all.py. Changing source invalidates the corresponding hash.

## What is checked

The driver builds temporary executables, checks symbolic identities, runs up
to nine processes concurrently and overwrites the 92 ball records, four tables
and two diagnostic SVGs. The final PASS requires opposite determinant signs
in 30 brackets, both two-radius bounds throughout each bracket, and a radial
cover including an analytic tail for the quadrupole. An exception or nonzero
exit is a failed replay. See Sections 2–5 of the manuscript for the mathematical
argument and its assumptions. Run the separate coordinate derivation with

    python3 -B independent_tensor.py

It derives all tensor components and compares the curvature expressions with
weyl_exact.txt. For the optional independent 256-bit logit-coordinate check
of the highlighted quadrupole and all three smallest-q brackets run

    python3 -B independent_ode.py

These two optional cross-checks are separate from the timed replay.
The interval solver is enclose.cpp with curvature.inc. The
endpoint estimates and profile tail are in certificate.py and profile.py.
The decimal endpoints in spectrum.csv are exact. Bracketed values enclose
midpoint plus or minus radius. Use the lower endpoints for lower bounds.
The 348 entries of profile.csv are samples. The interval proof uses full
segments in balls/profile.ball. The exploratory sweeps approx.csv and high.csv
and the legacy SVGs play no role in the proof.

## Paper figures

With Matplotlib installed (optional), run python3 -B plots/draw.py from here.
This writes the two vector PDFs in figures/. Plotting uses midpoints for display
only and never supplies data to the verifier.
