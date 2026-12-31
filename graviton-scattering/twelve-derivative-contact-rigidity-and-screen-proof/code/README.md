# Four-dimensional contact rigidity and differentiated screen observations

Jannik Schilling

This distribution accompanies the paper on twelve-derivative contacts, rational screen descent and six-Weyl plane-wave visibility. It contains exact coefficient data, proof sources, finite tests and signed determinant enclosures. The geometric hypotheses, the row-module and rotating-jet proofs, and the analytic interpretation are given in the paper.

## Running the checks

Use a fresh extraction with Bash, standard Unix tools and an unoptimized Python interpreter. Each command verifies the manifest first and works on a private temporary copy. Set PYTHON to the interpreter path as needed. The numerical and proof commands can run in separate environments.

* Run `bash replay.sh check` with Python 3.10 or later. This checks cross-file consistency, recomputes witness rows with rational interpolation, and compares the full signed matrix stream.
* Run `bash replay.sh exact` with python-flint 0.9.0 and SymPy 1.14.0 to regenerate all blocks, bounds, frame tests, flux experiments and volume tests. JOBS defaults to one. The second evaluator uses permutation characters, a changed shift frame and independently polarized invariants.
* Run `bash replay.sh balls` for the C verifier with FLINT 3, GMP and MPFR development headers and libraries. On Linux this command limits virtual memory to 950000 KiB. For both C and C++17 in release and sanitizer modes use `bash replay.sh native` with GCC on Linux or Apple Clang and Homebrew on arm64 macOS. GMP C++ support is required. This stronger comparison uses the recorded FLINT output for Linux 3.0.1 or macOS 3.6.0. Other versions may print different balls. The linked libraries are ordinary installed builds.
* Run `bash replay.sh negative` with Python and the C dependencies for corruption tests, including the individual unit changes to all 118 signed determinants. Run this command through the wrapper. Its component deliberately corrupts files in the temporary copy. Optimized Python fails closed.
* Run `bash replay.sh lean` with Lean 4.37.1. Set L to the absolute path of the matching lean executable and M to the root of a project with Mathlib and its dependencies built under .lake/packages. Both suites compile the unchanged statements first. The first uses lean/changes.tsv and the second uses scripts/edits.txt, Bad.lean and Refute.lean. Run `python3 scripts/mutate.py .` in a disposable copy to regenerate the latter two from the edits. Expected error diagnostics appear only in the negative tests.

## Reading the evidence

Each block file is indexed by weight, leg count and minority count. Its G array gives oriented bracket triples. Type zero is an angle, type one a square. Sum over all permutations within each chirality with multiplicity. See [the words](Graphs.md) for the kernel convention. The independent array gives points, pivots and evaluations. Each cut stores labels, pivot indices and full rows together with null vectors and, where needed, counts from polynomial expansion. A suffix indicates the minimum retained physical degree. Free soft spinors and stationary soft spinors are separate charts.

The seven columns of the volume family are the two chiral sextics, three mixed sextics and the conjugate pair in the order specified in the paper. The cross family uses three stationary soft legs and one additional null wave. The pp22 family fixes one spinor on each soft leg according to helicity. It differs from two plane directions with both spinors fixed up to scale.

The exact integer stream is [minors.txt](evidence/minors.txt). Each header gives a label, size and signed determinant followed by the rows. The C program checks the inventory and exact FLINT integer determinant before the ball test. The C++ program uses GMP fraction-free elimination. Enclosures prove lower bounds. Symbolic identities and the domain count provide the upper bounds. The checksum list binds file contents and requires a trusted distribution.

The proof reports cover individual algebraic identities, implications and arithmetic checks. They do not constitute a formal verification of a metric theory. The separate mutation suites can use overlapping theorem names. The twelve remaining directions at weight fourteen are leading contacts. The weight-sixteen calculation covers four and five legs. The seven-column restriction is specific to the indicated weight-seventy-two subspace.

## Figures

The figures directory contains the three self-contained TikZ sources. Run pdflatex on each source with the Palatino and Pazo fonts available. The first figure illustrates the charged area. The second uses the strict integer thresholds from the block calculation. The last plots the fifteen signed determinants of the explicit crossing in units of one thousand.
