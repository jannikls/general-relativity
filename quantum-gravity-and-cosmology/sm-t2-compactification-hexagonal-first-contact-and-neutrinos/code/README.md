# Hexagonal first contact and neutrino bounds

Jannik Schilling, independent researcher · janniklschilling@gmail.com

These files reproduce the periodic one-loop calculation for four massless
bosonic polarizations and three neutrino masses. The shape proof applies to
this truncated function, including formally short cycles. The implications
for nonsupersymmetric vacua require the physical assumptions in the paper.

## Numerical verification

Extract to a clean directory. Use Linux, Bash, standard text utilities,
Python 3.12 and python-flint 0.9.0. Use a fresh environment with this
dependency installed. Run from the extracted directory.

    sha256sum -c SHA256SUMS
    bash check.sh

The checker runs serially at 256 and 512 bits with one arithmetic thread.
It rejects disabled assertions and checks the distribution on every entry.
Use the external archive digest as the trust anchor. The local manifest
detects file changes and does not authenticate a distributor.

For individual transcripts run any of the following with 256 or 512.
For the alternative solver set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS,
MKL_NUM_THREADS and FLINT_NUM_THREADS to 1, as in check.sh.

    python3 -B kernels.py 256
    python3 -B domain.py 256
    python3 -B run.py 256
    python3 -B contact.py 256
    python3 -B twists.py 256
    python3 -B recompute.py 256
    python3 -B plot_data.py 256

The shared kernel module evaluates heat moments and isolates the
tangencies. The main run adds both domain tests, tail bounds, direct
Bessel and Epstein checks, twists and density substitutions. The contact
calculation covers all potential weight crossings. The alternative solver
uses its own split, moments, root variables, cusp truncation and crossing
partition. It shares the arithmetic library and analytical assumptions.
Plot output gives area, base-ten logarithmic area and scale factor as the
first numeric columns of TOUCH, GAP and HISTORY respectively. The two
ordinates in each case follow the order of the curves in the paper.
Read a complete successful exit before relying on any printed result.

## Data

In results.tsv the unique key combines inputs, ordering, geometry, degrees
and LambdaBase. S denotes a circle with squared circumference B and H the
hexagonal representative of the torus threshold with area B. For 4 degrees
per species the last two columns are the Dirac critical lightest mass and
the sum in meV. For 2 they are the critical density in meV^4 at zero
lightest mass and its ratio to LambdaBase. All three numeric fields are
rounded to 30 decimal places. This precision applies to arithmetic on
fixed rounded constants only.

The four entries below are d(NO), d(IO), h and j in meV^2. The offsets
are (0,d,h) for normal and (0,j-d,j) for inverted ordering.

    60   74.90  74.90  2513  2484   NuFIT 6.0 with SK
    61   75.37  75.37  2511  2483   NuFIT 6.1 with SK
    70   74.49  74.37  2506  2505   NuFIT 7.0 ATM-tables
    71   74.51  74.38  2514  2526   NuFIT 7.0 ATM-IC23
    lo   72.39  76.53  2462  2435   smaller heavy offsets
    hi   76.62  72.27  2551  2555   larger heavy offsets

The replication density is exactly 26.245. The flat DESI DR2 plus CMB
reconstruction gives approximately 26.234410225821. Tag 70 uses both.
Tag 60 includes two further static densities obtained by evaluating
26.245 a^1.65 exp[-2.4(a-1)] at 11/16 and 2 for Dirac masses.
The corners are sensitivity tests without a joint confidence level.
See the paper for the release citations, conversion constants and proofs.

## Formal verification

Use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36)
on PATH and a built mathlib checkout at revision
58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf with its dependencies.
Set PKGS to the directory containing the mathlib checkout and sibling
dependency checkouts. From the extracted directory run

    bash lean-test.sh

The script checks versions, pins the two source files and changes.tsv,
builds in a temporary directory, and inspects all 75 axiom reports again
through a fresh importer. The 25 unchanged proofs must pass. Each changed
statement must produce a diagnostic in its owning declaration in both
the combined and individual tests. These are proof sensitivity tests.
The declarations formalize conditional reductions. The determinant,
theta comparison, physical kernel estimates, numerical inequalities
and interpretation as a stable physical vacuum require separate arguments.
