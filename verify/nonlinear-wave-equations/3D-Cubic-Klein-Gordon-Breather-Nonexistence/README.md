# Radial cubic Klein–Gordon breathers in three space dimensions

Jannik Schilling

Companion programs and interval records for *Nonexistence of Small-Amplitude Radial Breathers for the Focusing Cubic Klein–Gordon Equation in Three Space Dimensions*.

## Check the archive

Extract to a clean directory, keep the directory structure, and run from the directory containing this file.

~~~sh
python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
~~~

Python 3.12 and the standard library suffice. On GNU systems use sha256sum in place of shasum. The verifier rejects optimized Python before loading local modules. Run without -O, -OO or PYTHONOPTIMIZE. The expected inventory is exact. Keep new logs and build products outside the extracted tree.

## Recompute the serial inequalities

Use a C++20 compiler, FLINT 3 with Arb and Acb headers, MPFR and GMP. On Ubuntu 24.04 the development packages are clang, libflint-dev, libmpfr-dev and libgmp-dev. On Apple silicon the default additional prefix is /opt/homebrew. Set FLINT_PREFIX and CXX if necessary.

~~~sh
python3 -B verify_all.py --live
~~~

This builds a temporary reducer with four switchable comparison thresholds. The unmodified thresholds must reproduce certificate.txt byte for byte. Each tightened comparison must fail at the intended diagnostic with exit status one and no standard output. The archived records additionally cover two compiler builds with separately modified sources. The formulas and input files remain unchanged.

## Recompute producers

~~~sh
python3 -B replay.py cubic
python3 -B replay.py --recompute b0 b1
python3 -B replay.py --recompute --all
~~~

The last command can be slow. The runner compiles temporary copies, limits the deterministic worker pool to one worker and runs jobs in sequence. It never writes into the archive. For a strict comparison omit --recompute. A strict replay additionally requires every output digest to match the recorded Linux x86-64 build. On other FLINT versions and architectures the propagated error bounds can differ in their last digits. The recomputation mode always reports whether bytes agree. It requires the compiled interval tests to pass, checks both variation margins when selected and does not replace the historical data. The separate offline verifier always requires the exact recorded digests. Neither command needs a network account.

The C++20 entry points are producers.cpp for radial trajectories, kg_breather_cert.cpp for the cubic adjoint and kg3d_t4_cert.cpp for serial reduction. The last reads bounds.txt and jump.txt in the working directory. Header dependencies are included. Direct compilation uses -std=c++20 -pthread -Iinclude and links -lflint -lmpfr -lgmp. Use the runner for the local worker limit. The archived sources retain the original pool sizes.

| Job | Meaning |
| --- | --- |
| r00 through r12 | Lower endpoint, full bracket and upper endpoint for each of the two branches |
| a0, a1 | Imaginary-axis integration and singular heights |
| b0, b1 | Variation tubes at radius 16 |
| s0 through s47 | Shooting exclusions grouped by initial index modulo 48 |
| g0 through g47 | Strip columns grouped by global index modulo 48 |
| cubic | First inner jump from the regular triangle integral |

## Record formats

The decimal notation [a,b]e-p means the closed interval [a,b] multiplied by 10 to the power −p. The TSV files have no header. The mixed textual records use positional fields.

* leaves.tsv stores the tag, initial interval index, binary address starting with 1, left endpoint, right endpoint, radius and upper bound for four times the energy. Append 0 or 1 to go to a left or right child.
* columns.tsv stores the tag, branch, local column index, center, spacing, vertical step count, final height, largest disk ratio and bounds for the magnitudes of Q and its derivative.
* bounds.txt contains the signed real trajectories, the profile and height intervals, variation tests and summaries for all groups. The final E in each variation record bounds a norm of the nonlinear remainder. It differs from the energy in the leaf tests.
* jump.txt reports the numerator, polar coefficient, twice that coefficient and the imaginary half-jump. The historical field called residue denotes the coefficient of the inverse first power in a polar and logarithmic expansion.
* certificate.txt contains the serial bounds for the period and amplitude hypotheses, inner error, return gain and defect factor.
* kg3d_t4_raw.py independently reconstructs the rational cover and checks the Hamiltonian algebra, angular projections and numerical margins.
* producers.log, serial.log and mutations.log preserve build flags, source digests, paired response digests and timings. Workspace and run identifiers have been removed. The builds used GCC 13.3 and Clang 18.1 with the same Ubuntu FLINT 3.0.1 library. Sanitizers covered user code in the Clang run. The records alone do not prove the analytical estimates in the paper.

## Figures

The public archive includes the figure generator, vector artwork, a label ledger and the intermediate compression experiment. With pdfLaTeX, geometry, graphicx, xcolor, mathpazo and Palatino installed, use the commands below. TeX distribution differences can change PDF bytes. The second command also recompiles a one-worker version of the cubic calculation at 18 compression degrees and compares its intervals.

~~~sh
python3 -B make_figures.py --check
python3 -B make_figures.py --live --check
~~~

Without --check the generator replaces the plots in its own tree. Use a disposable copy for that operation. In the label ledger the logical prefix code/ denotes this directory.
