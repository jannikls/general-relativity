# Reproducibility and trust boundary

## Evidence levels

1. **Paper proofs.** The Wilson transfer, positivity, sphere pairings with signed background, reduced-walk count, SU(3) Haar integrals, conditional operator estimates, winding trial, long sides, periodic limit and reflection reconstruction require mathematical review. [ALL_L_MONOTONICITY](ALL_L_MONOTONICITY.md), [PROOF](PROOF.md) and [TRANSFER_PURITY_GEN2](TRANSFER_PURITY_GEN2.md) give the argument. They concern fixed lattice spacing.
2. **Interval calculations.** [check.cpp](src/check.cpp) treats the all-size comparison and the enlarged large-box radius. [lift.cpp](src/lift.cpp) checks the finite horizon, tail initialization and area invariant. The SU(2) [recombination](src/su2.cpp) and SU(3) [endpoint interpolation](src/three.cpp) use earlier low-layer and recoupling inputs. All four programs ran on nodeA, nodeB and nodeC at 256 and 512 bits. See the [Arb](logs/nodeA.arb), [lift](logs/nodeA.lift), [SU(2)](logs/nodeA.two) and [SU(3)](logs/nodeA.three) receipts and their Linux counterparts. They require the source algorithms, FLINT/Arb, compilers and upstream numerical inputs to be correct. The implementation uses analytic remainder bounds. Additional digits of precision cannot repair an incorrect inequality.
3. **Formal proofs.** Compilation used Lean 4.37.1 on the separate proof machine. [Gen.lean](lean/Gen.lean) proves conditional transport of the flux envelopes, growth in the invariant region, scalar block estimates and the conditional seed-to-limit theorem. [Extra.lean](lean/Extra.lean) checks both new covers by kernel reduction. The previously developed layer construction modules were recompiled, including the summable-spectrum estimates, propagation, trimming, flux recurrence and the limiting rectangle and spectral arguments. The [axiom audit](lean/Audit.lean) covers 104 named theorems with only the usual Lean dependencies (propositional extensionality, classical choice, quotient soundness, or none). No placeholder proofs or new axioms are in the development. [Controls](lean/Controls.lean) are renamed copies for testing. [Mutants](lean/Mutants.lean) intentionally fail and are excluded from positive builds.
4. **Monte Carlo.** [The empirical scan](CROSSOVER_4THEORY.md) has neither an interval certificate nor a mixing bound. The estimates never enter either proof.

### Exactly what Lean assumes

The statement YM.all_sizes takes positive lower and nonnegative upper envelopes, the comparison to the Wilson quantities, a finite comparison for sizes below 24 and a tail estimate. It proves the endpoint transport and strict contraction. YM.finite_trigger uses a tree of spectral update data with a single allowed seed, a rate budget, spectral realizations, the initial and recursive bounds on flux given the uniform trace, convergence of loop expectations, the charged trace comparison and a spectral moment inequality. It proves uniform trace control, area decay and exclusion of slow spectral weight from these hypotheses. There are supplementary lemmas for many of those hypotheses. The physical realizations, the proof that the Arb schedule supplies the full family of valid trees and budgets, and the correctness of numerical input intervals are external. In particular **there is no end-to-end Lean theorem taking only a Wilson coupling as input**. Zero placeholder proofs applies to the actual compiled statements. It does not formalize the remaining analytic steps.

### Inherited data and files

* The layer construction supplies the ten Lean modules from Grid through Closure, the Lean launcher and toolchain, the Arb wrapper, base header, starting scheduler, SU(2) recombination sources, and the lower, auxiliary, chain, overlap and original cell files. The base include is relocated. The horizon, cap, rate rounding and initialization in the scheduler are changed. All 1,540 SU(2) rows were recombined from deposited inputs. The earlier interval through 0.951 uses initial cover as in the layer construction.
* The vertex construction supplies the SU(3) block reader, character estimates, four-dimensional numerator routine and two sets of six node files. Paths were flattened. The lower trial and extension driver are changed. The previous prefix through 2.3841 is inherited. No rebuild of the upstream raw group tensors, 9j census or representation tails from scratch is claimed.
* The [input hashes](data/upstream.sha256) support a separate read-only comparison. Only selected project sources and numerical inputs were copied into this output directory. No upstream files were edited. No Lean build trees were transferred. Each job used its own remote temporary directory and removed it in a finally block, with absence checked over SSH. Logs record the paths. The numerical Linux processes were restricted by a 5,500,000 KiB virtual memory limit. The MC used std::thread on nodeA with 18 worker threads, without OpenMP. 

## Replay

From the sealed directory the following checks read files only. Python 3.12 and NumPy suffice. The upstream option expects the sibling projects to remain in place.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B verify.py --upstream
python3 -B crosscheck.py
~~~

The optional cross-check uses NumPy for an independent determinant and quadrature evaluation. The verifier checks source hashes in receipts, both precision outputs, all four agreements across hosts, all cells against the SU(2) archive, the SU(3) extension joins, mutation locations and audit dependencies. It independently regroups the raw MC rows and verifies the log ratios. It does not rerun FLINT or Lean.

To regenerate in a working copy, with the same SSH aliases, Clang C++20, FLINT 3, MPFR, GMP and existing remote mathlib paths, run the following. They overwrite evidence in the working copy. Precision and platform-specific last digits, timing, scheduling, file order and temporary paths may differ.

~~~sh
for h in nodeA nodeB nodeC
do
  python3 -B balls.py "$h" 0.610 0.507
  python3 -B lift.py "$h" './lift 256 && ./lift 512'
  python3 -B two.py "$h"
  python3 -B three.py "$h"
done
python3 -B leanrun.py
python3 -B jobs.py 2 > data/scan.in
python3 -B remote.py scan
python3 -B analyze.py scan
python3 -B diagnostics.py
~~~

The live Lean runner recreates controls and mutations locally from the positive files, uploads source only, checks the toolchain and compiles remotely. The test scripts use assertions, so leave Python and C++ assertions enabled. [remote.py](remote.py) checks source hashes after transfer. Logs named rejected-pilot, main and trial-0510 refer to the discarded pilot, a zero-job startup check and an intentionally overlarge endpoint. Only scan.log supplies the reported simulation. The manifest excludes itself.

The verifier also regenerates every summary column in memory and compares it with the stored table. This supplements the independent regrouping. For both packages the default check requires an intact manifest. Use --receipts-only only while rebuilding in an isolated copy. It skips the release seal.
