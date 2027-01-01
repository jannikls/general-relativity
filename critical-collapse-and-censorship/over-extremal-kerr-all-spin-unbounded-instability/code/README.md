# Over-extremal Kerr and the extremal interior

Jannik Schilling · 1 January 2027

[Technical notes](TECHNICAL_NOTES.md) give the analytical arguments.
[Numerical method](NUMERICAL_METHOD.md) specifies the estimates used in the programs.
The [cross-precision results](cross.json) summarize the two main computations.

## Main results

In units M = 1, each spin s = 0, 1, 2 and each fixed ℓ ≥ s has axisymmetric separated modes with growth unbounded above for every a > 1 and on r < 1 at a = 1. Negative-radius walls retain a negative test interval. The conclusion covers Dirichlet and finite real Robin coefficients continuous for all sufficiently large positive k, with decay at the retained right end. Arbitrary discontinuous or indefinitely rotating projective conditions require a separate analysis. A global initial-value theorem, singularity prescription and nonlinear instability are outside this result. Unboundedness at nonzero m for spins 1 and 2 remains open here.

For positive m the static thresholds are a_N = N / √(N²−m²), N ≥ ℓ+1 with ℓ ≥ max(s,m). The number strictly crossed is max(0, ceil(ma/√(a²−1))−ℓ−1), asymptotic to m / √(2(a−1)). Interpreting this as a count of all surviving growing modes would require an additional theorem. The post-birth formula is a leading matched asymptotic. The 26 tests at h = ν − N = ±0.01 give both predicted signs and deviations below 0.411% in the real part and 4.288% in the imaginary part, relative to the formulas. Negative h uses continued outgoing resonances.

### Axisymmetric benchmark, s = ℓ = 2

| Input | k = Im ω | E |
|---|---:|---:|
| a = 1.4 exactly | 7.07066010031989134 | 17.3745031407772241 |
| a = 1.000001 exactly | 6.74823224443399601 | 14.1777864203468238 |
| a = 1, interior | 6.74823130709461493 | 14.1777783796861543 |

### Oscillatory mode, s = ℓ = 2, m = 1

| Input | Re ω | Im ω |
|---|---:|---:|
| a = 1, interior | 0.78299038497246216 | 0.79119214874547108 |
| a = 1.000001 exactly | 0.78299001016210783 | 0.79119138863197229 |
| a = 1.00499 exactly | 0.78111873587860774 | 0.78741630185235306 |
| a = 1.1 exactly | 0.74529706854189566 | 0.72157052049026870 |
| ε = 0.0014142 exactly | 0.78299001016948409 | 0.79119138864693129 |
| ε = 0.1 exactly | 0.78111965091472261 | 0.78741813823140162 |

Here a = √(1+ε²). The last two inputs differ from the nearby exact decimal spins. The displayed values are rounded for reading. All 43 simultaneous zeros are enclosed at both precisions, with 86 strict coordinate containments. The 256- and 512-bit benchmark and oscillatory runs use respective complex polydisk radii 2⁻¹⁰⁰ and 2⁻²⁰⁵.

### Argument principle, exact extremal inner region

The open box is −2 < Re ω < 5 and 0.1 < Im ω < 4.2. The count includes multiplicity. Seven angular levels are enclosed as a group and every higher level is excluded by a separate interval cover.

| s | m | Count at 256 and 512 bits | Radial arcs per run | Interior cells |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 22,809 | 235 |
| 1 | 1 | 1 | 23,276 | 250 |
| 1 | 2 | 1 | 25,149 | 229 |
| 2 | 0 | 2 | 32,865 | 295 |
| 2 | 1 | 2 | 31,744 | 331 |
| 2 | 2 | 4 | 35,878 | 343 |

The winding implementation is mixed precision. It uses Arb/Acb at the stated precision for the angular operator, phases, tail exclusion and independent point checks, and outward binary64 disks for the continuous radial segments. The radial arcs depend on the IEEE and compiler assumptions in the numerical method. The interior count does not assign a uniform a > 1 range to the table.

## Files and trust model

| Files | Contents |
|---|---|
| modes.py, mode*.json | Independent two-equation shooting, local contraction and exact-input comparisons. A leading k selects the axisymmetric calculation, e specifies ε. |
| throat.py, edge*.json | Eight full-line counterexamples. The second command-line field gives the initial real offset in units of ε. |
| birth.py, post*.json | 13 pairs at ν−N = ±0.01. Case digits give s, ℓ, m, N. |
| exact.py, identities.py and corresponding JSON | Exact symbolic identities, 416 monic polynomial and residue tests, 472 threshold checks, 64 count samples, 119 far-tail pairs and both conducting-wall reductions. |
| wind.py, tube.cpp, wind*.json | Angular comparison, radial tubes and per-cell winding traces. The two sector digits are s and m. |
| exclude.py, tail*.json | Higher-mode exclusion, with area and strict positivity checks. |
| labels.py, anchors.py and corresponding JSON | Angular indices of the 17 principal and edge modes, plus 168 separate Arb radial comparisons on each host. |
| check.py, windows.json, cross.json | Cross-precision root containment, phase trace re-summation, consistency with the rational Lean hypotheses and exact-data checks. |
| OverExtremalKerr.lean, Bounds.lean, kernel.log | 95 general declarations and 72 conditional numerical results. The 167 axiom reports contain only propext, Classical.choice and Quot.sound. |
| lean.sh, mutations.awk, mutants.idx, negative.log, mutations.log | Live negative tests. 30 general statements and 72 interval or winding statements were altered with proofs retained. All 102 failed inside their indexed spans. Negative diagnostics are intentional. |
| replay.sh, SHA256SUMS | Isolated replay and complete file inventory excluding the manifest itself. |

Lean checks algebra, inequalities, a continuous crossing argument, level escape and conditional consequences of intervals. It does not derive the spectral problem, prove all operator estimates, or verify the numerical executables. Mutation rejection is a proof sensitivity test. It does not in general constitute a formal disproof of the altered theorem.


## Reproduction

Unpack into an empty directory on Linux x86-64. Start with `shasum -a 256 -c SHA256SUMS`. Compare the digest of the manifest with the separately distributed release note. Use a clean directory, including hidden entries. The driver validates the 63 names, rejects links and duplicates, and works in temporary storage. Do not copy a Python environment into the release directory.

The reference environment uses Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SymPy 1.14.0, Bash, Perl shasum, GCC 13 and GNU binutils. The saved-record check needs only python-flint beyond the standard library. Run with assertions enabled. Both `python3 -B -O check.py` and `PYTHONOPTIMIZE=2 python3 -B check.py` must exit unsuccessfully. A plain direct invocation should use `python3 -B check.py` to avoid leaving a bytecode directory. The scripts use one numerical thread. The host fields are public run labels. The label run-A denotes the 256-bit calculation and cross-summary. The label run-B denotes the 512-bit calculation. Each main run contains 19 numerical records. The largest saved numerical resident set was 68,804 KiB.

| Command | Purpose |
|---|---|
| `bash replay.sh check` | Check saved data and all contraction rows, input grids, signs, coordinate containment, angular labels, phase traces, rational windows and cross-summary. |
| `bash replay.sh shifted` | Re-evaluate the 43 local inclusions at each precision using different matching points and symmetric imaginary differences. |
| `bash replay.sh boundary` | Repeat only the contour calculation at 384 bits with altered subdivisions and verify the six integers and 177,405 accepted arcs. |
| `bash replay.sh full` | Compile the radial kernel and regenerate all 38 main records from the equations. Compare parsed records, allowing only the process memory field to change. |
| `bash replay.sh lean` | Rebuild the 167 declarations and their axiom reports and require rejection of both the 102 archived variants and 15 additional variants. |

The full and boundary commands use the reference numerical and compiler environment. Changes in eigenbasis proposals or arithmetic can alter trace subdivisions and trigger a mismatch requiring inspection. The shifted and boundary computations are optional independent checks of the main calculations. They share parts of the numerical implementation. No shared library is distributed.

For the Lean command, use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) with a compatible built Mathlib. Set LEAN_PATH to its absolute build library paths and those of its dependencies, for example from `lake env printenv LEAN_PATH` in the Mathlib project. Set LEAN_BIN to the absolute path of the matching lean executable if it is outside PATH. The driver compiles in a fresh directory. It compares the axiom log and mutation spans and checks actual error locations. The files negative.log and mutations.log record expected failures in the original set of 102. The additional 15 use the extra selectors in mutations.awk.

These computations concern separated linear solutions only. The count at exact extremality uses outward binary64 disks for continuous radial arcs and Arb/Acb for angular and phase arithmetic, high-index exclusion and point comparisons. Eight finite full-line examples violate a uniform coefficient 0.0974. No optimal or limiting coefficient follows.
