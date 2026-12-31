# Scope, provenance and replay

## Evidence levels

The mathematical statement refers to pure 4D Wilson lattice SU(2) or SU(3), with lattice spacing fixed at one and all four periodic lengths tending to infinity. It concerns a common periodic state, a gap of its reconstructed physical transfer and fundamental coordinate rectangles. Arbitrary-boundary uniqueness, another representation's tension, all-size monotonicity of electric flux, a continuum scaling limit and a physical crossover location are outside this result.

This is a computer-assisted extension under the analytic and arithmetic hypotheses of the linked work. There are three distinct levels of verification.

1. The proof on paper uses transfer analysis's prefix and fixed-spacing implication, layer construction's SU(2) layer and trial estimates, vertex construction's SU(3) vertex inequalities, and the new estimates in the two group notes. We checked all 91 transfer analysis manifest entries. We did not independently reconstruct every earlier prefix interval. [Selected source and input digests](data/upstream.sha256) support read-only checks in the original workspace.
2. The new cell recombinations, inputs check, propagation and disk comparisons ran at 256 and 512 bits with FLINT/Arb on nodeA, nodeB and nodeC. The shell enumeration uses integer combinatorics, Arb input roots and padded binary64 sums. The fresh 2.43 vertex table was generated once on nodeA, with directed arithmetic, MPFR and a standard C++ thread launcher. The SU(2) layers use the [pinned code](layer/canli.json) and the layer construction's rounding analysis on nodeC. The lower trial and guards use local python-flint at both precisions. Earlier nodes and exact tensors are shared inputs. There is no claim of six independent arbitrary-precision evaluations of every group integral. The assumptions include correct FLINT, GMP, MPFR, elementary arithmetic, compiler rounding behavior, numerical library error models, truncation estimates and table generation.
3. [Lean 4.37.1](logs/lean.log) on leanhost compiled the positive modules and controls. The 106 audited statements use no placeholders. Five are axiom-free and 101 use only the ordinary Lean axioms propext, Classical.choice and Quot.sound. [Extra](lean/Extra.lean) proves integer coverage in chunks. [Recouple](lean/Recouple.lean) checks scalar consequences of the new estimates. [Gen](lean/Gen.lean) includes a conditional finite trigger. It takes the spectral realization, update trees and budgets, flux initialization and iteration, limiting loop comparison and spectral inequalities as hypotheses. The analytic identification with Yang–Mills, derivation of the numerical input bounds and correctness of the C++ and Python implementations remain outside Lean. The check is not an end-to-end formal Yang–Mills theorem.

## Files and resources

The transfer analysis supplied the starting C++ headers, scheduler, trial code, runner conventions and Lean modules through Gen. Grid was shortened to its checker. The vertex construction supplied the vertex engine, exact table, lattice helpers and 2.37 and 2.40 T2 data. The layer construction supplied the SU(2) layer driver, retained node inputs and derivation of the shifted lower bound. External source downloads are pinned by commit and digest. See [priority](PRIORITY.md). All upstream work was read-only.

The Linux numerical runners set a 1600000 KiB address-space limit per process. The maximum measured nodeB executable RSS was 69656 KiB. Large layer generation ran elsewhere. nodeA used standard C++ threads with no OpenMP. All remote jobs used disposable directories, and [the cleanup check](logs/cleanup) revisited the recorded paths. No local Lean build cache was copied. 

## Verification

Run the following from the result directory with Python 3.12. The first three commands require only the artifact and standard tools. The fourth also checks the sibling files.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B breaker.py
python3 -B verify.py --upstream
~~~

The verifier checks hashes for actual compiled dependencies, positive controls and mutation locations, both precision outputs, host agreement, decoded vertex and layer data, lower and guard receipts, shell envelopes, and correspondence with the Lean cells. Older preliminary runs uploaded some headers that those translation units never included. Those unrelated hashes can differ.

## Regeneration

Use a disposable copy because generation replaces receipts. Requirements include the four SSH aliases, clang++ with C++20, FLINT 3, MPFR and GMP including gmpxx, a configured remote Lean and mathlib installation as in [check.sh](lean/check.sh), and Python with python-flint, NumPy and SciPy for the optional node and trial work. The Linux layer target creates its own environment. The following rebuilds the new tables before the three-host replay. For a replay from saved inputs only, run the final command alone.

~~~sh
bash nodecheck.sh
python3 -B generate.py
(cd layer && bash prepare.sh && bash lower.sh)
(cd layer && python3 -B layers.py nodeC 1.05 1.024 1.028 > ../logs/replay.layer)
bash two.sh
bash replay.sh
~~~

The node comparison checks for matching decimal ceilings. Timings, temporary names, platforms and rounding details can change after regeneration. The supplied manifest authenticates the archived bytes only in the sense of detecting subsequent changes relative to that manifest.
