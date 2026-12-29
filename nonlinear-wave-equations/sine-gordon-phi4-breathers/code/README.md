# Radial sine-Gordon and quartic breathers in three space dimensions

Jannik Schilling

This companion supplies the numerical and formal material for *Nonexistence of radial sine-Gordon and* \(\phi^4\) *breathers in* \(3+1\) *dimensions through* \(45\varepsilon/\sqrt{\lambda}\) *and restrictions without spatial symmetry*.

## Replaying the recorded results

Run from the root of this extracted distribution. Python 3.12 with assertions enabled, SymPy 1.14.0 and mpmath 1.3.0 suffice. If needed, install the latter two in a virtual environment using **python3 -m pip install -r requirements.txt**. The following replay uses no network, credentials, other project files, compilers or Lean installation.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2 MODAL_PROFILE=personal
python3 -B verify.py
~~~

The driver checks the inventory before and after the calculations. The [recorded output](verification.log) covers the calculations between those two inventory checks. Lines marked REJECT report deliberate negative controls. Checksums record file identity. All records here are unsigned.

* [Field reductions](check/fields.py) test harmonic products with both real components, signed gaps, numerical budgets, the sine endpoint and weighted identities. There are 405 sampled phase tests. They supplement the analytic proof.
* [Interval checks](check/intervals.py) include 168 exact reflected monomial integrals and 1024 coefficients of inverse shifts. [The moment argument](cert/MOMENTS.md) explains the descending induction, the two distinct cutoff slots and the infinite residual tail. The forward calculation uses no previously computed residue.
* [Geometry](GEOMETRY.md) gives the scalar equation, tests on intervals of initial data, variation tubes and complex strips. [The coverage checker](check/geometry.py) reconstructs the exact dyadic endpoints and tests for missing, repeated and non-strict leaves. [Table checks](check/records.py) include the brackets, height limits, strides, transverse tests and signed Robin margins for both sets of records. The 1012 and 672 root intervals yield 2128 and 777 terminal intervals, respectively. All 2595 strip columns are required. The sweeps overlap directly.
* [The independent jump calculation](check/stokes.py) compares a rational exterior Laurent sum with the angular series and analyzes the independent quartic continuations. Numerical extrapolation and the separate high-precision shot are corroboration. Their many displayed digits carry no extra guarantee.
* [Lean replay](lean/replay.py) checks the source, dependencies, axiom queries and the controls against the [kernel transcript](lean/replay.log). The live procedure below runs the kernel again.

## Arithmetic and file conventions

The field equation is \(u_{tt}-\Delta u+u=F(u)\). The positive cubic force, labeled **displayed**, is \(u^2+u^3/2\) with \(\lambda=29/24\). The shifted well, labeled **shifted**, is \(3u^2/2-u^3/2\) with \(\lambda=3/2\). The sine force is \(u-\sin u\), with \(\lambda=1/8\). The [comparison with prior work](PRIORITY.md) uses one lateral imaginary part of a real cosine coefficient.

An interval written [a,b]e-d represents the integers multiplied by \(10^{-d}\). In [the forward records](cert/records/) the quartic numerator is \(\sqrt3 K_2\), the residue is \(K_2/2\) and the magnitude of the half jump is \(\pi K_2/2\). For each law the forward interval is contained in two historical adjoint intervals. The files literal.txt and literal_direct.txt belong to the positive cubic force, base.txt and direct.txt to the shifted well. Those historical outputs and bessel.txt are comparison data. The original optimized forward calculations completed before a spending limit interrupted two additional instrumented jobs. A separate replication subsequently obtained the same streams for both laws with GCC and with Clang under address and undefined-behavior sanitizers and integer trapping. The fresh calculation below rebuilds the forward proofs with the selected compiler.

The main directories [cert/geometry](cert/geometry/) and [shot/records](shot/records/) contain reference results from x86-64 with FLINT 3.0.1. The [second calculation](replication/) used arm64, Apple Clang 17 and FLINT 3.6.0 with at most two explicit workers per job. [Stream hashes](check/streams.tsv) cover each of 106 jobs for the first two profiles, 37 jobs for the third and 32 exterior sweeps, on each platform. The checker reconstructs the first 106 streams from aggregate tables. Across platforms 71 of 175 geometry streams agree byte for byte. Some interval bounds and radii depend on arithmetic-library rounding. The two calculations give the same printed center and height intervals and both pass all cover tests. Both quartic streams and the sine stream agree byte for byte with their distributed records.

## Fresh interval calculation

Use a C++20 compiler and development headers and libraries for FLINT 3 with Arb and Acb, GMP and MPFR. The default compiler is c++. Set CXX for a different compiler and FLINT_PREFIX if include and lib are under a nonstandard installation prefix. Each command builds in a temporary directory. The second includes the first and then runs all 175 geometry jobs.

~~~sh
python3 -B recompute.py --constants
python3 -B recompute.py
~~~

The three arithmetic streams must reproduce the distributed bytes. Coverage is checked directly on the new geometry, allowing platform-dependent radii. To reproduce the supplementary floating-point checks in a disposable copy with GMP C++ support, use the commands below. The profile argument selects a mesh. The continuation arguments are degree, cosine cutoff, law and precision in bits.

~~~sh
cd check
c++ -O2 -std=c++20 profile.cpp -lgmpxx -lgmp -o profile
c++ -O2 -std=c++20 conformal.cpp -lgmpxx -lgmp -o conformal
for mesh in 1 2; do ./profile "$mesh" > "profile-$mesh.txt"; done
for law in 0 1; do
  ./conformal 640 28 "$law" 960 > "conformal-640-28-$law-960.txt"
  ./conformal 1080 42 "$law" 1472 > "conformal-1080-42-$law-1472.txt"
done
python3 -B geometry.py
python3 -B stokes.py
~~~

## Fresh Lean verification

Use a fresh copy, Git and Elan with Lean 4.37.1. The first run may need several gigabytes and network access to the pinned dependencies. In a shell at the distribution root run

~~~sh
cd lean
export LEAN_NUM_THREADS=2
lake exe cache get $(sed -n 's/^import //p' Breathers.lean)
python3 -B replay.py --live
~~~

The driver checks all nine dependency revisions and tracked files, builds the module, queries all 112 declarations and runs ordinary and fresh kernel checks. It creates local.log and two Lean files with isolated control and modified statements. All 19 controls should compile and all 19 changed statements should fail inside their proofs. A failed trial shows sensitivity of that proof. It need not show the altered statement is false.

The [source](lean/Breathers.lean) contains 90 theorems and 22 definitions. The statements specify the input hypotheses.

| Source lines | Scope |
|---|---|
| 24–546 | Force, phase and translation algebra, spectral sums, temporal integrals and tested exclusion given field estimates |
| 547–733 | Signed moment implications, divisor separation, probability bound and quartic endpoint |
| 736–841 | Absorption, normalized source, linearization and backward integral estimates |
| 844–1082 | Recurrences, slow and fast estimates, conditional numerator bounds and ordered limits |
| 1084–1295 | Angular integral, series and 100-place enclosure |

The quartic implications recover 33 places from interval hypotheses on \(10^{40}\mathcal N\). The numerical moment error analysis, C++ arithmetic, strip integrations, field estimates, Wronskian identification, matching, compactness, sine endpoint and mass growth are outside the formal check. The continuum PDE conclusions rely on the paper. The radial threshold is existential for each bound on period multiples. The general-field exclusion through \(2\varepsilon/\sqrt\lambda\) requires a uniform bound on rescaled squared mass. The nonradial problem through 45 in the same units remains open.

## Figures

[The figure generator](make_figures.py) uses direct vector paths and typeset Palatino labels. In a copy use **python3 -B make_figures.py** to regenerate the three PDFs and their label record. The original build used NumPy 2.1.3, SciPy 1.15.3 and pdfLaTeX from TeX Live 2022 with mathpazo, Palatino, geometry, graphicx and xcolor. The plotted scalar curves illustrate the equation. The certified information comes from the interval files.
