# Gravitational scattering in the Kerr interior

Jannik Schilling. Supporting calculations for *Quantitative gravitational interior scattering of rotating Kerr black holes*.

## Offline verification

Unzip into a clean directory. Use Python 3.12 with mpmath 1.3.0 installed. No sibling repository, compiler, network access or Modal login is needed for this check.

    python3 -B verify.py
    shasum -a 256 -c SHA256SUMS

The verifier checks its complete inventory, tests explicit rejection of both Python optimization modes by every Python file, checks the stored remote receipts against the source bytes and individual outputs, evaluates independent decimal identities, verifies all interval indices and reconstructs the convergence table. A saved receipt is a record of execution. This step does not rerun the PDE, Arb or symbolic derivations. Use a fresh extraction if you add files. Keep output outside the distribution.

## Independent execution

The full remote harness uses Modal 1.5.3 and an authenticated personal profile with workspace jannik-21093. It refuses credential and server overrides and checks the resolved workspace before submitting work. It requires a new or empty external output directory.

    MODAL_PROFILE=personal python3 -B replay.py ../fresh-replay

The worker receives only the explicitly enumerated source files. It uses Ubuntu 24.04 on x86-64, GCC 13, FLINT 3, SymPy 1.14.0 and python-flint 0.9.0. Release and address/undefined-behavior sanitizer builds run every job with contraction disabled. The driver requires identical standard output, an empty diagnostic stream, zero exit status and exact equality to each combined archive. It also regenerates rhs.hpp and tests all 93 pairs of interval bounds with an independent ball calculation. The external directory receives replay.json and cells.txt. A fresh run has its own app identifier. No C++ or Arb work runs on the client.

For independent use without that account, the C++ and symbolic sources are standalone. On a suitable **remote** x86-64 worker with the above dependencies, from the extracted directory, the following examples use an external directory for build products.

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    work=$(mktemp -d)
    g++ -std=c++20 -ffp-contract=off -pthread -Iinclude -O2 scatter.cpp -o "$work/scatter" -lflint -lgmp -lmpfr
    g++ -std=c++20 -ffp-contract=off -pthread -Iinclude -O2 vacuum.cpp -o "$work/vacuum"
    "$work/scatter" panel 1
    "$work/scatter" axis 500 2
    "$work/scatter" limit 3 3
    "$work/vacuum" 950 450 64 tidal
    python3 -B identities.py
    python3 -B geometry_check.py
    python3 -B derive.py > "$work/rhs.hpp"
    cmp rhs.hpp "$work/rhs.hpp"
    python3 -B cells.py > "$work/cells.txt"

The exact job lists are in personal.jobs. The compiler option -O2 is unrelated to Python's -O and -OO. The supplied grproof files are the required interval wrapper and the metric and Christoffel routines extracted from the shared library.

## Interpretation of the files

* scattering.txt uses whitespace-separated records and closed decimal intervals with integer endpoints and a common power of ten. MODE gives milli-spin, degree, signed azimuthal number, spin weight, term count, separation constant, complex smaller-power coefficient, complex finite part, complex logarithm coefficient and modulus. Complex numbers occupy two consecutive intervals. STATIC gives degree, spin weight, four matrix entries by row and log multiplier. AXIS gives milli-spin, degree, spin weight, exact limit, complex traveling transmission and scaled reflection, and absolute transmission error. Reflection is divided by i omega at negative spin and multiplied by i omega at positive spin.
* EDGE gives absolute azimuthal number and the two weighted constants. CELL gives interval index, absolute azimuthal number and the two lower bounds. TAIL gives the interval index and lower bounds for the scaled negative-spin and ordinary positive-spin axisymmetric values. LIMIT gives degree, positive azimuthal number, separation constant, two complex limiting coefficients and both moduli. Negative spin precedes positive spin. The 40-digit lower estimates are conservative. The continuous proof requires the analytic bounds in the paper.
* cells.txt gives interval index, absolute azimuthal number and two independent smaller-power bounds. cells.py uses a different truncation and tighter recurrence factors. coefficient_check.py checks the spin relations including the finite parts. symbolic.log records the exact Kerr and Ricci tests.
* evolution.csv and tidal.csv contain 21 CUT rows and one ERR row per run. Each row begins with tag, milli-spin, milli-amplitude and grid size. CUT adds two cut numerators over eight, area radius, Hawking mass, then five local area scale and Kretschmann pairs from pole to equator at steps of pi/8. ERR adds the five RMS constraints, five peak values in the same order, minimum local scale, minimum lapse, initial Kerr curvature error (zero placeholder for pulses) and the signed symmetry diagnostic. convergence.csv lists three resolutions and the measured orders where tested.
* No saved evolution reaches later than 7.2 mass units. A boundary optical equation integrated backward from 96 supplies initial data. No late-time hypothesis of the conditional mass law is certified by these grids.
