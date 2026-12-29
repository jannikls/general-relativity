# Separated modes on the 63/64 : 1 : 3 Kerr–Newman–de Sitter slice

Jannik Schilling

This companion contains the interval programs, job lists, both sets of numerical output, formal sources and reproduction instructions for the paper. All parameter values reported as finite decimal bounds in the paper are rational. The frequency convention is exp(−iωt + imφ), with the event horizon radius set to one. The positive scalar mass squared varies with rotation.

## Start with the recorded results

Run from the root of the extracted archive with unoptimized Python 3.12, SymPy 1.14.0 and mpmath 1.3.0. The checksum lists use paths relative to their own directories. On systems with GNU coreutils, sha256sum -c is equivalent to shasum -a 256 -c.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
shasum -a 256 -c SHA256SUMS
python3 -B replay.py
python3 -B geometry/ground.py
python3 -B r2/verify_all.py
python3 -B r3/verify_all.py
python3 -B geometry/hod.py
python3 -B geometry/isolation.py
python3 -B geometry/orbit.py
~~~

These commands check the recorded bytes, algebra, interval endpoints, partitions, auxiliary implications and formal transcripts. They do not execute the C++ integrations or the Lean kernel. The independent orbit calculation first finds a candidate by floating point iteration. The proof of the displayed digits uses rational signs, integer square roots and monotonicity. The exact resultant calculation isolates the crossing on the physical sheet. The additional output files in geometry give the reference answers. A small change in the floating point residual is immaterial to the integer tests.

## Repeat the interval calculations

The numerical runs used x86-64 Ubuntu 24.04, GCC 13.3, the Ubuntu libflint-dev package 3.0.1-3.1build1 with Arb and Acb, GMP and MPFR. Install build-essential, libflint-dev, libgmp-dev and libmpfr-dev, including support for the GCC address and undefined-behavior sanitizers. The Python drivers invoke g++ in fresh temporary directories. The two build configurations and per-job byte counts and hashes are recorded in the JSON receipts. Some programs schedule up to eight explicit C++ workers. The thread environment above is separate from those workers. Full reproduction is computationally intensive. A different platform or arithmetic-library version may give different last-place bounds or subdivision decisions.

~~~sh
python3 -B replay.py --run r3/cert/rate.cpp --index 0
python3 -B replay.py --run r3/coupled/cert/branch.cpp --index 10
python3 -B replay.py --run all
python3 -B geometry/ground.py --run
~~~

The first two commands illustrate individual jobs. The last two repeat the complete paired calculation. For each of 25 programs, the source and argument list are in cert, the output of the optimized build is in results and the separately instrumented output is in instrumented. The receipts directory binds both streams to the job arguments, source, headers and flags. The two configurations use the same linked arithmetic libraries. Each input must succeed in both builds and return identical bytes.

There are 597 pairs under r2 and 1094 under r3. Both prograde loop programs take the smaller of two exact upper endpoints directly. The full strip proof uses strip.cpp. The upper-band check in phase.cpp is redundant. See [the radius and damping cover](r3/PHASE.md). The direct axis calculation includes all 64 jobs through 1/8, including job 47 on the extra band. Its 16 finer overlap jobs are retained. The proof through 7/64 needs only 56 of the 64 direct jobs.

One additional pair certifies the real mass signs on 128 squared-spin cells. The ground driver assembles its translation unit by renaming the entry point of r3/axis/cert/base.cpp and appending geometry/ground.cpp. The hash of this complete source appears in geometry/ground.json. The two output streams are ground-release.txt and ground-sanitize.txt. This gives 1692 paired runs in total, including the redundant calculations.

## How to read the records

- The positive-frequency scalar proof starts with r2/cert/signed.cpp, scalar.cpp, scalarwide.cpp, scalarps.cpp and retro.cpp. The remaining frequency regions are covered by r3/retro, r3/axis and r3/cert. The programs enclose closed parameter cells. The analytic passage from their tests to spectral exclusion is in the paper.
- The coupled local solves use r2/cert/modes.cpp and connect.cpp. Continuous tracking is proved only on the short interval covered by r3/coupled. The script [panels.py](r3/coupled/panels.py) checks the anchors and tighter polynomial bounds. [map.py](r3/coupled/map.py) checks both polynomial spin identities using the [matrix coefficients](r2/data/intertwiner.tsv).
- An endpoint pair followed by e−d denotes both integers multiplied by 10 to the power −d. The index, derivative, absolute determinant and absolute wedge fields are bounds on full panels. A negative lower endpoint for a norm can arise from outward rounding. The fixed-spin slope field of a local solve has no derivative meaning.
- Supplementary calculations include local scalar contacts outside the spin interval, a model for the asymptotic shift, and static or small-spin comparisons. The four reference centers in [r2/data](r2/data/README.md) are comparison data only. The main proof has its own mass bracket. Neither high-azimuth existence above the scalar boundary nor the proposed coupled strip through 10 to the power −1000 follows from the numerical checks.
- The coupled mode violates the half-index gap. Conditional on physical realization and excitation this supports a local obstruction to weak regularity. Neither reconstruction nor a generic or nonlinear conclusion is included.

## Formal material

The two Lean 4.37.1 projects are separate. They share module and theorem names. The 85 and 52 authored declarations check supporting algebra, order and interval logic under stated hypotheses. They do not verify the physical equations, contour constructions, interval evaluations or spectral theorems. Read the [first project](r2/lean/README.md) and [second project](r3/lean/README.md) for precise examples. The replay logs bind the sources to the declaration inventories and standard axiom dependencies.

For fresh builds, use separate disposable copies with Elan, Git, Bash, Python 3 and access to the pinned dependencies. Each command runs from the indicated directory and may require a substantial Mathlib download.

~~~sh
(cd r2 && bash lean_check.sh > replay.log 2>&1 && python3 -B lean/verify.py --check-log replay.log)
(cd r3 && bash lean_check.sh > replay.log 2>&1 && python3 -B lean/verify.py --check-log replay.log)
~~~

## Figures and appendix

The figures use vector paths and typeset Palatino labels. The original build used pdfLaTeX from TeX Live 2022 with palatino, mathpazo, graphicx, geometry and xcolor. The figure comparison requires the same fonts and TeX binaries. Without --check the generator replaces the two figure PDFs and their label record. The two appendix tables are generated using rational endpoints and directed rounding.

~~~sh
python3 -B make_figures.py --check
python3 -B geometry/records.py > records.tex
~~~
