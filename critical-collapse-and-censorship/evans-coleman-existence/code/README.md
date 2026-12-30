# Evans–Coleman radiation fluid

Jannik Schilling

Companion to *Computer-Assisted Existence, Sonic-Point Real-Analyticity, Right-Half-Plane Monopole Mode Stability, and Analytic Background Transfer for the Evans-Coleman Radiation-Fluid Critical Collapse Spacetime*.

This is an unrefereed computer-assisted argument. The right-half-plane spherical count and the all-degree axial exclusion concern analytic modes modulo regular gauge. Positive-degree polar exclusion has outstanding hypotheses on the differentiated estimates, angular currents and finite determinants. The exact frequency cover alone cannot settle them.

## Check the archive

Use a fresh extraction. Keep the environment and build directories outside this tree. Use Python 3.11 or later with the versions in requirements.txt, installed in an external environment. The following commands run without network access once the dependencies are present.

    shasum -a 256 -c SHA256SUMS
    python3 -Bu replay.py

The replay checks the inventory before and after the calculation. It performs fixed-point integer interval shooting, an integer comparison for high frequencies, integer Fourier and Bernstein tests, exact algebra, the rational coverage and deletion tests, seed regeneration, the refined ball-valued transfer, real bracket and endpoint checks, the axial flux and the comparison on the expanded strip. It checks the stored signed counts and numerical margins. It does not invoke a compiler or proof assistant.

## Regenerate numerical work

For the additional native calculations use a C++20 compiler and development headers and libraries for FLINT 3 with Arb, MPFR, GMP and its C++ interface. Use CXX for the compiler executable and CPPFLAGS and LDFLAGS for additional include and library search paths. Do not enable fast math. The driver uses new temporary directories and deletes them on exit. No numerical job uses the network.

    python3 -Bu recompute.py
    python3 -Bu recompute.py allpaths

The first command runs seed, profile, growth, rings, rectangles, tile and paths. Any subset can be named on the command line. The final job in the second command recounts the stored 109 grids in four orientations or variants. The full native calculation takes substantially longer than the inventory replay. The native comparisons use enclosures and strict inequalities. Last-place radii can differ between machines.

## Where the evidence enters

* proof/fields contains the 28 triples of text lines defined in Section III. The 400-bit fixed-point implementation in proof/check.py uses them as trial coefficients. proof/tail.py supplies the independent spherical comparison. proof/reduction.py, linear_ricci.py, identities.py and the equations directory cover algebraic reductions. endpoints.py refines the chart endpoint and checks reported decimals.
* seed/background.py starts from the three printed decimals in that file. The seed job regenerates both the long and short arrays and requires byte equality. numeric/validation.py checks the full long array against numeric/production, then reconstructs the ball-valued transfer and the sign tests. The precision labels 256 and 512 share certain 512-bit preparations. The generation precision of the seed is 420 bits.
* samples/grid.txt gives the upper half of the 416-point table including both real endpoints. The four ring files support the independent integer tests. The rings and rectangles jobs regenerate the separate higher-node calculations. The growth job checks the two undifferentiated current matrices. The companion does not certify high-order differentiated positivity.
* For 6077 the replacement grid is samples/points with samples/grids.json and outer exponent 2082. The historical 077 files in inputs/Coverage/grids preserve the original table for geometric comparison. The path driver substitutes the replacement. numeric/schedule has columns for chart, start numerator, subdivision denominator, raised order, suggested nodes, radius exponent and growth proposal. The tile job solves afresh and compares only after solving. samples/alternate256 and samples/alternate512 are reference exports. evidence/tile-full.txt and evidence/fresh-tile.txt distinguish a reference calculation from a repeat. The two sets of small radii describe raw nodes. evidence/initial.txt records the first calculation, and evidence/recount.txt records the separately propagated path errors. Inserted zeros test orientation.
* geometry.py verifies rational joins, closed endpoints, partition trees and the shorter sufficient list. coverage.py checks the same reach by a separate interval extension and simultaneous deletion of 201 windows. POLAR_REVIEW.csv gives the retained identifiers by degree. The input tables and counts for other windows are conditional data. Their original individual radial solves have not all been repeated or identified with the physical determinants. The companion provides the exact geometry and signed recounts, not a reconstruction of every historical solve.
* bounds.py cross-checks the printed thresholds. The evidence directory contains compact records of the calculations. The continuous equations, analytic existence steps, homotopies and interpretation of the quotient are justified in the paper.
* make_figures.py --check compares all three vector plates and label data against a fresh TikZ build with pdfLaTeX, mathpazo and the matching font distribution. The figures illustrate the bounds. Their displayed curves use rounded plotting coordinates.

## Formal statements

The formal directory contains Lean sources, the toolchain pin, the Mathlib manifest and the dependency query transcript. These are abstract lemmas. In particular Coverage.Seal.master takes a physical implication as an argument. Neither the PDE nor the interval run has been certified end to end by Lean.

For a separate replay on a provisioned build host use a disposable copy of formal outside the checked inventory, with Lean 4.37.1 and the Mathlib revision in lake-manifest.json. Build the imported libraries and then check the remaining files.

    lake build EC Coverage
    lake env lean CheckAxioms.lean
    lake env lean Seal.lean

The transcript includes repeated queries and declarations that use no axioms. The only reported dependencies are propositional extensionality, classical choice and quotient soundness. No compiled Lean artifacts or dependency checkout are distributed.

