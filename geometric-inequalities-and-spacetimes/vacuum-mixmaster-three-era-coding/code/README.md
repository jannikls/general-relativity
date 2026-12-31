# Three-era Mixmaster coding on the three-sphere

Jannik Schilling • Computational supplement • December 31, 2026

The paper concerns eight relative balls of vacuum data on the marked three-sphere. All conclusions on the evolution are finite in time. The primary ledger and a second set of enclosures concern homogeneous references. The nonsymmetric centers are given by an analytic conformal fixed point. The calculations do not evaluate that fixed point in floating point.

## Verify the saved evidence

From a clean extraction with Python 3.12 and SymPy 1.14, run

```sh
python3 -B verify_all.py
```

This checks the file inventory, saved compiler receipts, both precision blocks, both independent observation schedules, all 28 pair comparisons, exact exit substitutions, conformal identities, the spatially varying tilt, the Weyl tests, ten changed ledger controls, the two five-wall examples, the slow-incidence counterexample and the Lean diagnostics. Keep Python assertions enabled. Use a separate output directory for builds so that the file inventory remains valid. The SHA-256 manifest covers every file except itself.

## Reintegrate

Use a C++20 compiler and development headers for FLINT with Arb, MPFR and GMP including the C++ interface. Run the line for the intended environment. The second argument is an output directory outside this tree.

```sh
python3 -B cert/replay.py linux-gcc ../gcc-results
python3 -B cert/replay.py linux-clang ../clang-results
python3 -B cert/replay.py darwin-clang ../arm-results
```

The recorded Linux configurations use x86-64, FLINT 3.0.1 and CPU affinity 0,1. On Linux launch with `taskset -c 0,1` on a machine allowing those CPUs. The arm64 configuration uses FLINT 3.6.0 with Homebrew's standard prefix. The replay compares the toolchain profile and output, so a different platform or FLINT version may require adapting the profile in a copy. Each line compiles the primary code twice, executes both precisions in each binary and then builds the second integrator and runs both passes. Temporary build directories are removed on exit. The saved files identify platforms by compiler profile. The only serialization difference between platforms is the version string.

The primary program in `cert/ix.cpp` uses the shipped headers and tests every tube and endpoint. Each row of `cert/ledger.json` contains the precision, FLINT version and eight orbit records. Each orbit gives the word, initial positive ratio, legs, step count and terminal time. A leg contains the slot (0 for x), post-zero time, active bracket at that witness, exit time, positive ratio and three marked exit components. An integer bin b means the closed interval [b,b+1] times 10⁻⁸, including for negative b. An exit at the lower time edge defines the paper's decimal sampling protocol. Post-zero times are distinct from zeros. The common interval ends at 1088 even when the last integration step extends farther.

The independent code in `cert/independent.cpp` uses the direct FLINT interface. Its first pass takes no input. Its second receives the words and time bins alone. In `cert/independent.txt` each lower and upper pair is in units of 10⁻¹⁰. A root row lists the slot, time and bracket at the zero. A post row gives the witness amplitude. An autoexit row gives the slot and time. A sample lists completed legs, ratio and three components, then the scalar K at an era start. An end row gives word, steps, uniform residual bits and terminal time. A pair row gives the words, maximum ratio distance and scalar distance at the first differing digit. The Linux text is stored once. The platform-specific JSON receipts include the hashes of both traces and the input schedule.

## Recheck the formal module

The supplied Lean toolchain is pinned to 4.37.1. Use a prebuilt mathlib checkout at revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf` with its dependencies in a Lake packages directory. Set `LEAN_PACKAGES` to the absolute path of that directory. It contains mathlib and its sibling packages with compiled imports. Use Linux with Lean and leanchecker on the executable search path.

```sh
python3 -B lean/check.py --live
sh lean/kernel.sh
```

The first command rebuilds the module, checks axiom reports, elaborates 22 control propositions and tests all 22 changed statements with retained proofs. The expected diagnostics are preserved in `lean/remote.log`. The second command recompiles and performs kernel replay. The recorded module hash and kernel result are in `lean/kernel.log`. No compiled proof objects or installed dependency trees are distributed.

## Check the typeset numbers

Build the companion article with pdfLaTeX, BibTeX and two further pdfLaTeX passes. In its directory run `pdftotext -raw manuscript.pdf raw`. From this supplement pass the path to the article directory as the sole argument of `python3 -B check_numbers.py`. The script needs the TeX source, auxiliary file, generated bibliography and raw text. The archived figure sources can be rebuilt separately with pdfLaTeX.

The numerical check reconstructs the five tables from the certificates and exact algebra and checks all plotted markers. It also compares the full multiset of unsigned printed numeric tokens with the source, figure labels and generated numbering. Superscript joins are split using powers present in the source. Extraction, fonts or pagination may differ with other tool versions. This check covers transcription and provenance. Signs in observation tests and analytic inequalities require their own checks. The scripts do not prove the energy estimates or the elliptic and geometric arguments.

## Reading the proofs

The files in `notes` give supporting calculations with their own equation numbers. The main proof uses ORBITS, STABILITY, SYMMETRY and OBSERVATIONS. EXIT and WEIGHTS have separate model assumptions. The latter uses a history-dependent gap power and treats spatial freezing only for the Fourier estimate. Lean proves selected first-integral, algebraic, separation and geometric implications under explicit hypotheses. It does not certify the C++ implementation or the full Einstein evolution.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
